
"""
Reproduce the baseline scientific analysis
for six selected Wind interplanetary shocks.

Run from the project directory:

    python scripts/reproduce_baseline.py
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

    original = pd.read_csv(
        "results/final_shock_analysis.csv"
    ).set_index("Event_ID")

    output_dir = Path("results/reproduction")

    output_dir.mkdir(
        parents=True,
        exist_ok=True
    )

    records = []

    validation_parameters = [

        "Density_compression",
        "Magnetic_compression",
        "Theta_MC",
        "Theta_VC",
        "Theta_MX3",
        "Slope_up",
        "Slope_down",
        "Slope_change",
        "Band_power_ratio",
        "PSD_ratio_005Hz",
        "Relative_fluctuation_ratio",
        "Welch_blocks_up",
        "Welch_blocks_down"

    ]

    for _, event in events.iterrows():

        event_id = event["Event_ID"]

        print("Reproducing:", event_id)

        magnetic, plasma = load_selected_event(
            event
        )

        result, spectra = analyze_shock_revised(

            magnetic,
            plasma,

            pd.Timestamp(
                event["Shock_time_UTC"]
            ),

            window=10,
            buffer=1,
            fmin=0.02,
            fmax=0.20,
            min_blocks=3

        )

        result["Event_ID"] = event_id
        result["Group"] = event["Group"]

        records.append(result)

        # Compare with original scientific results

        for parameter in validation_parameters:

            expected = original.loc[
                event_id, parameter
            ]

            calculated = result[parameter]

            passed = np.isclose(

                calculated,
                expected,
                rtol=0,
                atol=1e-5

            )

            if not passed:

                raise ValueError(
                    f"{event_id}: {parameter} "
                    f"does not reproduce"
                )

        spectra.to_csv(

            output_dir /
            f"{event_id}_spectra.csv",

            index=False

        )

        print(
            "Passed all",
            len(validation_parameters),
            "validation tests"
        )

    reproduced = pd.DataFrame(records)

    reproduced.to_csv(

        output_dir /
        "reproduced_baseline_results.csv",

        index=False

    )

    print()

    print("REPRODUCTION COMPLETE")

    print("Events:", len(reproduced))

    print(
        "Validation tests passed:",
        len(reproduced) *
        len(validation_parameters)
    )

    print()

    print(
        reproduced[[

            "Event_ID",
            "Density_compression",
            "Slope_up",
            "Slope_down",
            "Band_power_ratio"

        ]].round(4).to_string(index=False)
    )


if __name__ == "__main__":

    main()
