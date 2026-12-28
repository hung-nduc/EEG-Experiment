"""Read the EDF+D files that the Natus EEG system exports.

What an EDF file looks like
---------------------------
An EDF file has three parts, one after the other:

1. a general header of 256 bytes (number of records, record length, number of signals);
2. a signal header of 256 bytes per signal (label, unit, scaling, samples per record);
3. the data records. Here each record holds 1 s of every signal as 16-bit integers.

Why a special reader is needed
------------------------------
The "D" in EDF+D means discontinuous: the operator paused and resumed the recording.
Every record therefore stores its own start time in a text channel called
"EDF Annotations". A reader that ignores those times joins the pieces end to end and puts
every event after a pause too early (by up to 41.8 s in our files).

Main function: ``read_edfd``. Run this file with a path to print a summary of a recording:
    python edfd.py recording.edf
"""

import sys

import numpy as np

GENERAL_HEADER_BYTES = 256
SIGNAL_HEADER_BYTES = 256  # per signal
BYTES_PER_SAMPLE = 2  # samples are 16-bit integers
ANNOTATION_CHANNEL = "EDF Annotations"

# Order and width (bytes) of the fields in the signal header. The header lists one field
# for ALL signals, then the next field for all signals, and so on.
SIGNAL_HEADER_FIELDS = [
    ("label", 16),
    ("transducer", 80),
    ("unit", 8),
    ("physical_minimum", 8),
    ("physical_maximum", 8),
    ("digital_minimum", 8),
    ("digital_maximum", 8),
    ("prefiltering", 80),
    ("samples_per_record", 8),
]

# Separator bytes inside the annotation channel, as defined by the EDF+ standard.
END_OF_ANNOTATION = b"\x00"
END_OF_TEXT = b"\x14"
START_OF_DURATION = b"\x15"


def read_signal_headers(header_bytes, number_of_signals):
    """Split the signal header into its fields.

    Parameters
    ----------
    header_bytes : bytes
        The signal header, 256 bytes per signal.
    number_of_signals : int
        Number of signals in the file.

    Returns
    -------
    dict
        Field name -> list with one text value per signal.
    """
    fields = {}
    position = 0
    for field_name, width in SIGNAL_HEADER_FIELDS:
        fields[field_name] = [
            header_bytes[position + i * width : position + (i + 1) * width]
            .decode()
            .strip()
            for i in range(number_of_signals)
        ]
        position += width * number_of_signals
    return fields


def convert_digital_to_microvolts(
    digital_values, digital_minimum, digital_maximum, physical_minimum, physical_maximum
):
    """Convert the stored integers to microvolts with the scaling in the header.

    The header gives two pairs of points that lie on a straight line: the smallest and
    largest integer, and the voltages they stand for. The gain is the slope of that line.
    """
    gain = (physical_maximum - physical_minimum) / (digital_maximum - digital_minimum)
    return (digital_values - digital_minimum) * gain + physical_minimum


def read_record_annotations(annotation_bytes):
    """Read the start time and the event marks stored in one data record.

    The first entry of every record is its true start time. Later entries, if any, are
    marks such as "Eyes Closed", each with its own time.

    Parameters
    ----------
    annotation_bytes : bytes
        Content of the annotation channel in one record.

    Returns
    -------
    record_start_s : float
        True start of the record, in seconds from the start of the file.
    annotations : list of (float, str)
        Time in seconds and text of each mark in this record.
    """
    entries = annotation_bytes.split(END_OF_ANNOTATION)
    record_start_s = float(entries[0].split(END_OF_TEXT)[0])

    annotations = []
    for entry in entries:
        # An entry looks like: time [0x15 duration] 0x14 text 0x14 text ...
        parts = entry.split(END_OF_TEXT)
        has_text = len(parts) > 2 and parts[1]
        if not has_text:
            continue
        time_s = float(parts[0].split(START_OF_DURATION)[0])
        for text in parts[1:]:
            if text:
                annotations.append((time_s, text.decode(errors="ignore")))
    return record_start_s, annotations


def read_edfd(file_path, wanted_channels):
    """Read selected channels of an EDF+D file together with the true record times.

    Parameters
    ----------
    file_path : str
        Path of the EDF file.
    wanted_channels : list of str
        Channel labels to read, for example ["Cz", "Oz", "A1", "A2"].

    Returns
    -------
    record_start_times_s : numpy.ndarray
        True start time of every record, in seconds from the start of the file.
    signals_uv : dict
        Channel label -> array of shape (records, samples per record), in microvolts.
    sampling_rate_hz : float
        Sampling rate of the first wanted channel.
    annotations : list of (float, str)
        Time in seconds and text of every mark in the file.
    unit : str
        Unit written in the header for the last wanted channel.
    """
    with open(file_path, "rb") as edf_file:
        file_bytes = edf_file.read()

    # 1. General header: three numbers at fixed byte positions.
    number_of_records = int(file_bytes[236:244])
    record_duration_s = float(file_bytes[244:252])
    number_of_signals = int(file_bytes[252:256])

    # 2. Signal header.
    data_start = GENERAL_HEADER_BYTES + number_of_signals * SIGNAL_HEADER_BYTES
    headers = read_signal_headers(
        file_bytes[GENERAL_HEADER_BYTES:data_start], number_of_signals
    )
    labels = headers["label"]
    samples_per_record = [int(value) for value in headers["samples_per_record"]]

    # 3. Data: one row per record. Inside a row the signals follow each other, so
    # first_column[i] is where signal i begins and first_column[i + 1] where it ends.
    samples_in_one_record = sum(samples_per_record)
    data_bytes = samples_in_one_record * BYTES_PER_SAMPLE * number_of_records
    records = np.frombuffer(
        file_bytes[data_start : data_start + data_bytes],
        dtype="<i2",  # little-endian 16-bit integer
    ).reshape(number_of_records, samples_in_one_record)
    first_column = np.cumsum([0, *samples_per_record])

    # True start time and marks of every record.
    annotation_index = labels.index(ANNOTATION_CHANNEL)
    annotation_columns = slice(
        first_column[annotation_index], first_column[annotation_index + 1]
    )
    record_start_times_s, annotations = [], []
    for record in records:
        record_start_s, record_annotations = read_record_annotations(
            record[annotation_columns].tobytes()
        )
        record_start_times_s.append(record_start_s)
        annotations.extend(record_annotations)

    # Wanted channels, converted to microvolts.
    signals_uv = {}
    for channel in wanted_channels:
        i = labels.index(channel)
        digital_values = records[:, first_column[i] : first_column[i + 1]].astype(float)
        signals_uv[channel] = convert_digital_to_microvolts(
            digital_values,
            float(headers["digital_minimum"][i]),
            float(headers["digital_maximum"][i]),
            float(headers["physical_minimum"][i]),
            float(headers["physical_maximum"][i]),
        )
        unit = headers["unit"][i]

    first_wanted = labels.index(wanted_channels[0])
    sampling_rate_hz = samples_per_record[first_wanted] / record_duration_s
    return (
        np.array(record_start_times_s),
        signals_uv,
        sampling_rate_hz,
        annotations,
        unit,
    )


def print_summary(file_path):
    """Print the sampling rate, the recording pauses and the marks of a file."""
    start_times_s, _, sampling_rate_hz, annotations, unit = read_edfd(
        file_path, ["Cz", "Oz", "O1", "A1", "A2"]
    )
    print("Sampling rate (Hz):", sampling_rate_hz, "| unit:", unit)
    print("Records:", len(start_times_s))
    print("First record starts at", start_times_s[0], "s, last at", start_times_s[-1])
    # Records are 1 s long, so any other step between two start times is a pause.
    for i in np.flatnonzero(np.diff(start_times_s) != 1.0):
        print(
            f"  pause after record {i}: {start_times_s[i]} -> {start_times_s[i + 1]} s"
        )
    print("Marks:", annotations)


if __name__ == "__main__":
    print_summary(sys.argv[1])
