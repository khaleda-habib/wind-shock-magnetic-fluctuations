
"""
Generate the five main scientific figures
for the Wind interplanetary shock study.

Run from the project directory:

    python scripts/generate_figures.py
"""

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from pathlib import Path

Path("figures/reproduced").mkdir(
    parents=True,
    exist_ok=True
)

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from pathlib import Path
from scipy.stats import linregress


# Load final scientific results

final_analysis_df = pd.read_csv(
    "results/final_shock_analysis.csv"
)

Path("figures").mkdir(exist_ok=True)


# Figure styling

plt.rcParams.update({

    "font.size": 11,

    "axes.labelsize": 12,

    "axes.titlesize": 11,

    "xtick.labelsize": 10,

    "ytick.labelsize": 10,

    "legend.fontsize": 10,

    "axes.linewidth": 1.0,

    "pdf.fonttype": 42

})


event_order = [

    "QP1", "QP2", "IM1",

    "QT1", "QT2", "QT3"

]

panel_labels = [

    "(a)", "(b)", "(c)",

    "(d)", "(e)", "(f)"

]

fmin = 0.02
fmax = 0.20


fig, axes = plt.subplots(

    2, 3,

    figsize=(15, 9),

    sharex=True,

    sharey=True

)

axes = axes.flatten()


for ax, event_id, panel in zip(

    axes,

    event_order,

    panel_labels

):

    event = final_analysis_df[

        final_analysis_df["Event_ID"] == event_id

    ].iloc[0]

    spectra = pd.read_csv(

        f"data/processed/{event_id}_spectra.csv"

    )

    f = spectra["Frequency_Hz"].to_numpy()

    P_up = spectra["PSD_upstream"].to_numpy()

    P_down = spectra["PSD_downstream"].to_numpy()


    # Plot positive finite spectral values

    valid_up = (

        (f > 0) &

        np.isfinite(P_up) &

        (P_up > 0)

    )

    valid_down = (

        (f > 0) &

        np.isfinite(P_down) &

        (P_down > 0)

    )


    ax.loglog(

        f[valid_up],

        P_up[valid_up],

        color="royalblue",

        linewidth=1.2,

        label="Upstream"

    )

    ax.loglog(

        f[valid_down],

        P_down[valid_down],

        color="darkorange",

        linewidth=1.2,

        label="Downstream"

    )


    # Highlight primary fitting range

    ax.axvspan(

        fmin,

        fmax,

        color="gray",

        alpha=0.12

    )


    # Fit upstream and downstream spectra

    mask_up = (

        valid_up &

        (f >= fmin) &

        (f <= fmax)

    )

    mask_down = (

        valid_down &

        (f >= fmin) &

        (f <= fmax)

    )

    fit_up = linregress(

        np.log10(f[mask_up]),

        np.log10(P_up[mask_up])

    )

    fit_down = linregress(

        np.log10(f[mask_down]),

        np.log10(P_down[mask_down])

    )

    f_fit = np.geomspace(

        fmin,

        fmax,

        100

    )

    fitted_up = (

        10**fit_up.intercept *

        f_fit**fit_up.slope

    )

    fitted_down = (

        10**fit_down.intercept *

        f_fit**fit_down.slope

    )


    # Dashed lines show fitted power laws

    ax.loglog(

        f_fit,

        fitted_up,

        "--",

        color="navy",

        linewidth=2

    )

    ax.loglog(

        f_fit,

        fitted_down,

        "--",

        color="saddlebrown",

        linewidth=2

    )


    # Event information

    theta = event["Catalog_theta"]

    compression = event["Density_compression"]

    ratio = event["Band_power_ratio"]


    ax.set_title(

        f"{panel} {event_id} | {event['Group']}\n"

        + rf"$\theta_{{Bn}}={theta:.1f}^\circ$"

        + f"  |  r = {compression:.2f}"

    )


    annotation = (

        f"Upstream slope = {fit_up.slope:.2f}\n"

        f"Downstream slope = {fit_down.slope:.2f}\n"

        f"Upstream R² = {fit_up.rvalue**2:.2f}\n"

        f"Downstream R² = {fit_down.rvalue**2:.2f}\n"

        f"Power ratio = {ratio:.2f}"

    )

    ax.text(

        0.04,

        0.04,

        annotation,

        transform=ax.transAxes,

        fontsize=9,

        verticalalignment="bottom",

        bbox=dict(

            facecolor="white",

            edgecolor="gray",

            alpha=0.90,

            boxstyle="round,pad=0.4"

        )

    )


    ax.set_xlim(0.005, 1.0)

    ax.grid(

        True,

        which="major",

        alpha=0.20

    )

    ax.tick_params(

        direction="in",

        which="both",

        top=True,

        right=True

    )


# Shared labels

for ax in axes[3:]:

    ax.set_xlabel("Frequency (Hz)")

for ax in [axes[0], axes[3]]:

    ax.set_ylabel(

        r"Magnetic PSD (nT$^2$/Hz)"

    )


# Shared legend

handles, labels = axes[0].get_legend_handles_labels()

fig.legend(

    handles,

    labels,

    loc="upper center",

    bbox_to_anchor=(0.5, 0.96),

    ncol=2,

    frameon=False

)

fig.suptitle(

    "Magnetic Fluctuation Spectra Across "

    "Six Interplanetary Shocks",

    fontsize=16,

    y=0.995

)

fig.tight_layout(

    rect=[0, 0, 1, 0.92]

)


# Save high-resolution figures

fig.savefig(

    "figures/reproduced/Figure_1_comparative_PSD.png",

    dpi=300,

    bbox_inches="tight"

)

fig.savefig(

    "figures/reproduced/Figure_1_comparative_PSD.pdf",

    bbox_inches="tight"

)

plt.show()

print("\nFIGURE 1 CREATED SUCCESSFULLY")

print("Saved PNG and PDF versions")

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from pathlib import Path

Path("figures").mkdir(exist_ok=True)

# Load scientific results

final_analysis_df = pd.read_csv(
    "results/final_shock_analysis.csv"
)

robustness_df = pd.read_csv(
    "results/combined_robustness_summary.csv"
)

# Calculate baseline normalized band power

final_analysis_df["Normalized_band_power_ratio"] = (
    final_analysis_df["Band_power_ratio"] /
    final_analysis_df["Magnetic_compression"]**2
)

# Merge baseline and sensitivity results

plot_df = final_analysis_df.merge(

    robustness_df.drop(columns=["Group"]),

    on="Event_ID",

    validate="one_to_one"

)

assert len(plot_df) == 6

# Define geometry-specific colors and markers

styles = {

    "Quasi-parallel": {
        "color": "royalblue",
        "marker": "o"
    },

    "Intermediate": {
        "color": "gray",
        "marker": "D"
    },

    "Quasi-perpendicular": {
        "color": "darkorange",
        "marker": "s"
    }

}

fig, axes = plt.subplots(
    1, 2,
    figsize=(13, 5.5)
)

panels = [

    (
        "Band_power_ratio",
        "Power_ratio_min",
        "Power_ratio_max",
        "Absolute band power ratio",
        "(a)"
    ),

    (
        "Normalized_band_power_ratio",
        "Normalized_ratio_min",
        "Normalized_ratio_max",
        "Normalized band power ratio",
        "(b)"
    )

]

for ax, panel in zip(axes, panels):

    value, lower, upper, ylabel, label = panel

    for group, style in styles.items():

        subset = plot_df[
            plot_df["Group"] == group
        ]

        x = subset["Catalog_theta"].to_numpy()

        y = subset[value].to_numpy()

        yerr = np.vstack([

            np.maximum(
                0, y - subset[lower].to_numpy()
            ),

            np.maximum(
                0, subset[upper].to_numpy() - y
            )

        ])

        ax.errorbar(

            x, y,

            yerr=yerr,

            fmt=style["marker"],

            color=style["color"],

            markersize=8,

            capsize=5,

            elinewidth=1.6,

            linestyle="none",

            label=group

        )

        for _, row in subset.iterrows():

            ax.annotate(

                row["Event_ID"],

                (
                    row["Catalog_theta"],
                    row[value]
                ),

                xytext=(7, 7),

                textcoords="offset points",

                fontsize=10

            )

    # Unity: no power enhancement

    ax.axhline(
        1,
        color="black",
        linestyle="--",
        linewidth=1
    )

    # Conventional geometry boundary

    ax.axvline(
        45,
        color="gray",
        linestyle=":",
        linewidth=1
    )

    ax.set_yscale("log")

    ax.set_xlim(0, 105)

    ax.set_xlabel(
        r"Catalog shock-normal angle $\theta_{Bn}$ (degrees)"
    )

    ax.set_ylabel(ylabel)

    ax.set_title(label, loc="left")

    ax.grid(
        True,
        which="major",
        alpha=0.2
    )

    ax.tick_params(
        direction="in",
        which="both"
    )

handles, labels = axes[0].get_legend_handles_labels()

fig.legend(

    handles,

    labels,

    loc="upper center",

    ncol=3,

    frameon=False

)

fig.tight_layout(
    rect=[0, 0, 1, 0.91]
)

fig.savefig(

    "figures/reproduced/Figure_2_geometry_power.png",

    dpi=300,

    bbox_inches="tight"

)

fig.savefig(

    "figures/reproduced/Figure_2_geometry_power.pdf",

    bbox_inches="tight"

)

plt.show()

print("FIGURE 2 CREATED SUCCESSFULLY")

fig, axes = plt.subplots(

    1, 2,

    figsize=(13, 5.5)

)

panels = [

    (
        "Band_power_ratio",
        "Absolute band power ratio",
        "(a)"
    ),

    (
        "Normalized_band_power_ratio",
        "Normalized band power ratio",
        "(b)"
    )

]

# Adjust labels to avoid overlapping text

offsets = {

    "QP1": (-30, 10),

    "QP2": (8, -14),

    "IM1": (-30, -16),

    "QT1": (8, 8),

    "QT2": (8, 8),

    "QT3": (8, 8)

}

for ax, panel in zip(axes, panels):

    value, ylabel, label = panel

    for group, style in styles.items():

        subset = plot_df[
            plot_df["Group"] == group
        ]

        ax.scatter(

            subset["Density_compression"],

            subset[value],

            color=style["color"],

            marker=style["marker"],

            s=90,

            edgecolor="black",

            linewidth=0.6,

            label=group

        )

        for _, row in subset.iterrows():

            ax.annotate(

                row["Event_ID"],

                (
                    row["Density_compression"],
                    row[value]
                ),

                xytext=offsets[row["Event_ID"]],

                textcoords="offset points",

                fontsize=10

            )

    ax.axhline(

        1,

        color="black",

        linestyle="--",

        linewidth=1

    )

    ax.set_yscale("log")

    ax.set_xlim(2.15, 3.12)

    ax.set_xlabel(
        r"Density compression ratio $n_d/n_u$"
    )

    ax.set_ylabel(ylabel)

    ax.set_title(
        label,
        loc="left"
    )

    ax.grid(
        True,
        which="major",
        alpha=0.2
    )

    ax.tick_params(
        direction="in",
        which="both"
    )

handles, labels = axes[0].get_legend_handles_labels()

fig.legend(

    handles,

    labels,

    loc="upper center",

    ncol=3,

    frameon=False

)

fig.tight_layout(
    rect=[0, 0, 1, 0.91]
)

fig.savefig(

    "figures/reproduced/Figure_3_compression_power.png",

    dpi=300,

    bbox_inches="tight"

)

fig.savefig(

    "figures/reproduced/Figure_3_compression_power.pdf",

    bbox_inches="tight"

)

plt.show()

print("FIGURE 3 CREATED SUCCESSFULLY")

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from pathlib import Path
from matplotlib.lines import Line2D

Path("figures").mkdir(exist_ok=True)

plt.rcParams.update({
    "font.size": 11,
    "axes.labelsize": 12,
    "axes.titlesize": 12,
    "xtick.labelsize": 10,
    "ytick.labelsize": 11,
    "legend.fontsize": 11,
    "pdf.fonttype": 42
})

# ==================================================
# FIGURE 4: COMPRESSION-MATCHED COMPARISON
# ==================================================

combined_df = pd.read_csv(
    "results/combined_sensitivity_analysis.csv"
)

pair_df = combined_df[
    combined_df["Event_ID"].isin(["QP2", "QT1"]) &
    combined_df["Success"].eq(True) &
    combined_df["Exploratory"].eq(False)
].copy()

config_order = [
    "0.02-0.2 Hz",
    "0.03-0.15 Hz",
    "0.04-0.25 Hz",
    "Long_window",
    "Buffer_2min",
    "Buffer_3min"
]

config_labels = [
    "Baseline",
    "0.03–0.15\nHz",
    "0.04–0.25\nHz",
    "15-min\nwindow",
    "2-min\nbuffer",
    "3-min\nbuffer"
]

fig, axes = plt.subplots(
    1, 2, figsize=(13, 5.3)
)

x = np.arange(len(config_order))

panels = [
    ("Band_power_ratio",
     "Absolute band power ratio", "(a)"),

    ("Normalized_band_power_ratio",
     "Normalized band power ratio", "(b)")
]

for ax, (variable, ylabel, label) in zip(
    axes, panels
):

    values = pair_df.pivot(
        index="Configuration",
        columns="Event_ID",
        values=variable
    ).reindex(config_order)

    assert values.notna().all().all()

    # Connect the two observations within
    # each analysis configuration

    for i in range(len(x)):

        ax.plot(
            [x[i]-0.13, x[i]+0.13],
            [
                values["QP2"].iloc[i],
                values["QT1"].iloc[i]
            ],
            color="gray",
            alpha=0.65,
            linewidth=1.4,
            zorder=1
        )

    ax.scatter(
        x-0.13,
        values["QP2"],
        color="royalblue",
        marker="o",
        s=85,
        edgecolor="black",
        linewidth=0.5,
        label=r"QP2: $\theta_{Bn}=21.3^\circ$",
        zorder=3
    )

    ax.scatter(
        x+0.13,
        values["QT1"],
        color="darkorange",
        marker="s",
        s=85,
        edgecolor="black",
        linewidth=0.5,
        label=r"QT1: $\theta_{Bn}=66.7^\circ$",
        zorder=3
    )

    ax.axhline(
        1, color="black",
        linestyle="--", linewidth=1
    )

    ax.set_yscale("log")
    ax.set_xticks(x)
    ax.set_xticklabels(config_labels)
    ax.set_ylabel(ylabel)
    ax.set_xlabel("Analysis configuration")
    ax.set_title(label, loc="left")
    ax.set_xlim(-0.5, len(x)-0.5)
    ax.grid(axis="y", alpha=0.2)
    ax.tick_params(direction="in", which="both")

axes[0].set_ylim(0.8, 35)
axes[1].set_ylim(0.3, 3.2)

handles, labels = axes[0].get_legend_handles_labels()

fig.suptitle(
    "Comparison of Two Nearly Compression-Matched Shocks",
    fontsize=15,
    y=0.97
)

fig.legend(
    handles,
    labels,
    loc="upper center",
    bbox_to_anchor=(0.5, 0.90),
    ncol=2,
    frameon=False
)

fig.subplots_adjust(
    left=0.09,
    right=0.98,
    bottom=0.20,
    top=0.78,
    wspace=0.28
)

fig.savefig(
    "figures/reproduced/Figure_4_matched_compression.png",
    dpi=300,
    bbox_inches="tight"
)

fig.savefig(
    "figures/reproduced/Figure_4_matched_compression.pdf",
    bbox_inches="tight"
)

plt.show()
plt.close(fig)

print("FIGURE 4 CORRECTED SUCCESSFULLY")


# ==================================================
# FIGURE 5: FINAL ROBUSTNESS SUMMARY
# ==================================================

baseline_df = pd.read_csv(
    "results/final_shock_analysis.csv"
)

robustness_df = pd.read_csv(
    "results/combined_robustness_summary.csv"
)

baseline_df["Normalized_band_power_ratio"] = (
    baseline_df["Band_power_ratio"] /
    baseline_df["Magnetic_compression"]**2
)

summary_df = baseline_df.merge(
    robustness_df.drop(columns=["Group"]),
    on="Event_ID",
    validate="one_to_one"
)

event_order = [
    "QP1", "QP2", "IM1",
    "QT1", "QT2", "QT3"
]

summary_df = (
    summary_df.set_index("Event_ID")
    .loc[event_order]
    .reset_index()
)

colors = {
    "Quasi-parallel": "royalblue",
    "Intermediate": "gray",
    "Quasi-perpendicular": "darkorange"
}

markers = {
    "Quasi-parallel": "o",
    "Intermediate": "D",
    "Quasi-perpendicular": "s"
}

fig, axes = plt.subplots(
    1, 3,
    figsize=(14, 5.3),
    sharey=True
)

panels = [
    (
        "Band_power_ratio",
        "Power_ratio_min",
        "Power_ratio_max",
        "Absolute band power ratio",
        1, True, "(a)"
    ),

    (
        "Normalized_band_power_ratio",
        "Normalized_ratio_min",
        "Normalized_ratio_max",
        "Normalized band power ratio",
        1, True, "(b)"
    ),

    (
        "Slope_change",
        "Slope_change_min",
        "Slope_change_max",
        r"Spectral slope change $\Delta\alpha$",
        0, False, "(c)"
    )
]

for ax, panel in zip(axes, panels):

    variable, lower, upper, xlabel, reference, log, label = panel

    for i, row in summary_df.iterrows():

        value = row[variable]
        low = row[lower]
        high = row[upper]
        group = row["Group"]

        xerr = np.array([
            [max(0, value-low)],
            [max(0, high-value)]
        ])

        ax.errorbar(
            value,
            i,
            xerr=xerr,
            fmt=markers[group],
            color=colors[group],
            markersize=8,
            capsize=5,
            elinewidth=2,
            linestyle="none"
        )

    ax.axvline(
        reference,
        color="black",
        linestyle="--",
        linewidth=1
    )

    if log:
        ax.set_xscale("log")

    ax.set_xlabel(xlabel)
    ax.set_title(label, loc="left")
    ax.set_yticks(np.arange(len(event_order)))
    ax.set_yticklabels(event_order)
    ax.grid(axis="x", alpha=0.2)
    ax.tick_params(direction="in", which="both")

axes[0].set_ylim(5.6, -0.6)

axes[0].set_xlim(0.8, 150)
axes[1].set_xlim(0.3, 25)
axes[2].set_xlim(-1.65, 1.65)

legend_handles = [
    Line2D(
        [0], [0],
        marker=markers[group],
        color=colors[group],
        linestyle="none",
        markersize=8,
        label=group
    )
    for group in colors
]

fig.suptitle(
    "Robustness of Magnetic Fluctuation Modification",
    fontsize=15,
    y=0.97
)

fig.legend(
    handles=legend_handles,
    loc="upper center",
    bbox_to_anchor=(0.5, 0.90),
    ncol=3,
    frameon=False
)

fig.subplots_adjust(
    left=0.07,
    right=0.98,
    bottom=0.14,
    top=0.78,
    wspace=0.12
)

fig.savefig(
    "figures/reproduced/Figure_5_robustness_summary.png",
    dpi=300,
    bbox_inches="tight"
)

fig.savefig(
    "figures/reproduced/Figure_5_robustness_summary.pdf",
    bbox_inches="tight"
)

plt.show()
plt.close(fig)

print("FIGURE 5 CORRECTED SUCCESSFULLY")
print("\nALL FIVE MAIN FIGURES ARE NOW READY")

print("ALL FIVE FIGURES GENERATED")
