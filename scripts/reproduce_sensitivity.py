
"""
Reproduce frequency and time-domain sensitivity
analysis for six Wind interplanetary shocks.

Run from the project directory:

    python scripts/reproduce_sensitivity.py
"""

import numpy as np
import pandas as pd

from pathlib import Path

from shock_analysis import (
    load_selected_event,
    analyze_shock_revised
)


def main():

    events = pd.read_csv(
        "results/portable_selected_events.csv"
    )

    reference = pd.read_csv(
        "results/combined_sensitivity_analysis.csv"
    )

    output_dir = Path("results/reproduction")
    output_dir.mkdir(parents=True, exist_ok=True)

    records = []
    validation_count = 0

    parameters = [
        "Slope_up",
        "Slope_down",
        "Slope_change",
        "R2_up",
        "R2_down",
        "Band_power_up",
        "Band_power_down",
        "Band_power_ratio",
        "Normalized_band_power_ratio"
    ]

    for _, event in events.iterrows():

        event_id = event["Event_ID"]

        print()
        print("=" * 60)
        print("EVENT:", event_id)

        magnetic, plasma = load_selected_event(event)

        configurations = reference[
            reference["Event_ID"] == event_id
        ]

        for _, config in configurations.iterrows():

            window = int(config["Window_min"])
            buffer = int(config["Buffer_min"])

            fmin = float(config["Frequency_min"])
            fmax = float(config["Frequency_max"])

            min_blocks = 2 if window == 5 else 3

            record = {
                "Event_ID": event_id,
                "Group": event["Group"],
                "Configuration": config["Configuration"],
                "Window_min": window,
                "Buffer_min": buffer,
                "Frequency_min": fmin,
                "Frequency_max": fmax,
                "Exploratory": window == 5
            }

            print("Testing:", config["Configuration"])

            try:

                result, spectra = analyze_shock_revised(
                    magnetic,
                    plasma,
                    pd.Timestamp(event["Shock_time_UTC"]),
                    window=window,
                    buffer=buffer,
                    fmin=fmin,
                    fmax=fmax,
                    min_blocks=min_blocks
                )

            except Exception as e:

                record["Success"] = False
                record["Error"] = str(e)

                if bool(config["Success"]):

                    raise RuntimeError(
                        f"Unexpected failure: {event_id}"
                    ) from e

                if str(e) != str(config["Error"]):

                    raise RuntimeError(
                        "Rejection reason does not reproduce"
                    ) from e

                validation_count += 1

                print("Expected rejection reproduced")

                records.append(record)

                continue

            if not bool(config["Success"]):

                raise RuntimeError(
                    "Previously rejected configuration "
                    "unexpectedly passed"
                )

            record.update(result)

            record["Normalized_band_power_ratio"] = (
                result["Band_power_ratio"] /
                result["Magnetic_compression"]**2
            )

            record["Success"] = True

            for parameter in parameters:

                calculated = record[parameter]

                expected = config[parameter]

                passed = np.isclose(
                    calculated,
                    expected,
                    rtol=0,
                    atol=1e-5
                )

                if not passed:

                    raise ValueError(
                        f"{event_id}: "
                        f"{config['Configuration']}: "
                        f"{parameter} does not reproduce"
                    )

                validation_count += 1

            records.append(record)

            print("All numerical checks passed")

    reproduced = pd.DataFrame(records)

    assert len(reproduced) == 42
    assert reproduced["Success"].sum() == 37

    reproduced.to_csv(
        output_dir /
        "reproduced_sensitivity_results.csv",
        index=False
    )

    print()
    print("SENSITIVITY REPRODUCTION COMPLETE")

    print("Configurations:", len(reproduced))

    print(
        "Successful:",
        reproduced["Success"].sum()
    )

    print(
        "Expected rejections:",
        (~reproduced["Success"]).sum()
    )

    print("Validation checks passed:", validation_count)


if __name__ == "__main__":

    main()
