#!/usr/bin/env python3
"""
Hybrid CC-rMeCBM workflow (synchronous Boolean updating):
- COBRApy evaluates the four possible (TRE1, PFK2) FBA constraint combinations.
- The resulting binary Sucrose/T6P outputs are converted into Boolean rules.
- BoolNet performs exhaustive synchronous attractor analysis on the resulting
  20-node hybrid transition network.
- COBRApy calculates fluxes for each attractor/trajectory state.

Important model assumption:
In the supplied notebook, FBA constraints depend on Boolean TRE1 and PFK2
only (plus fixed parameters). Therefore, for fixed sucrose uptake, ATPM and
thresholds, FBA feedback can be represented exactly by a 4-row truth table.
If additional Boolean nodes later change FBA constraints, update this workflow.
"""

from __future__ import annotations

import argparse
import itertools
import json
import shutil
import subprocess
import sys
from pathlib import Path

import pandas as pd
from cobra.io import read_sbml_model


NODES = [
    "CYCD3", "SCF", "RBR", "E2Fa", "E2Fb", "E2Fc", "E2Fe", "MYB73",
    "MYB3R1", "CYCB1", "CDKB1", "CYCA2", "KRP3", "APC", "TRE1",
    "PFK2", "SnRK1", "TOR", "Sucrose", "T6P"
]

INITIAL_STATE = {
    "CYCD3": 0, "SCF": 0, "RBR": 1, "E2Fa": 0, "E2Fb": 0,
    "E2Fc": 1, "E2Fe": 0, "MYB73": 0, "MYB3R1": 1, "CYCB1": 0,
    "CDKB1": 1, "CYCA2": 0, "KRP3": 0, "APC": 1, "TRE1": 0,
    "PFK2": 0, "SnRK1": 1, "TOR": 0, "Sucrose": 1, "T6P": 0
}

# Exact Boolean logic translated from min/max (AND/OR) in the uploaded notebook.
BASE_RULES = {
    "CYCD3":  "!SCF & Sucrose",
    "SCF":     "!APC & ((E2Fb & !RBR) | MYB3R1)",
    "RBR":     "(KRP3 | !CYCD3) & ((E2Fa & !RBR) | MYB3R1)",
    "E2Fa":    "(E2Fa | !E2Fc) & !(CDKB1 & CYCA2) & !RBR & (TOR | E2Fa)",
    "E2Fb":    "E2Fa & !RBR",
    "E2Fc":    "!(SCF & !KRP3 & CYCD3) & ((E2Fa & !RBR) | MYB3R1)",
    "E2Fe":    "!E2Fc | (E2Fb & !RBR)",
    "MYB73":   "E2Fb & !RBR",
    "MYB3R1":  "MYB73 | (MYB3R1 & CYCB1 & !KRP3)",
    "CYCB1":   "!APC & (MYB3R1)",
    "CDKB1":   "(E2Fb & !E2Fc) | MYB3R1",
    "CYCA2":   "!APC & MYB3R1",
    "KRP3":    "MYB3R1 & !(CDKB1 & CYCA2)",
    "APC":     "!E2Fe & ((E2Fa & !RBR) | MYB3R1 | MYB73)",
    "TRE1":   "CYCD3",
    "PFK2":   "E2Fa",
    "SnRK1":  "!T6P",
    "TOR":    "!SnRK1",
}

#    "CYCB1":   "!APC & (MYB3R1 | (!KRP3 & E2Fb & !E2Fc))",
def check_reaction(model, reaction_id):
    try:
        return model.reactions.get_by_id(reaction_id)
    except KeyError as exc:
        raise KeyError(
            f"Reaction ID {reaction_id!r} was not found in the SBML model. "
            "Check the reaction IDs in the configuration section."
        ) from exc


def prepare_model(model, solver, sucrose_uptake, root_growth_rate):
    model.solver = solver
    ext = check_reaction(model, "Ext37")
    tre1 = check_reaction(model, "R06103_c")
    pfk2 = check_reaction(model, "R04779_c")
    bio = check_reaction(model, "BIO_drain")
    ngam = check_reaction(model, "NGAM5")

    # Match the initial ATPM calculation in the supplied notebook.
    ext.bounds = (-sucrose_uptake, -sucrose_uptake)
    tre1.bounds = (0.0, 0.0)
    pfk2.bounds = (0.0, 0.0)
    bio.bounds = (root_growth_rate, root_growth_rate)
    ngam.bounds = (0.0, 1000.0)
    model.objective = "NGAM5"
    model.objective_direction = "max"

    atpm_solution = model.optimize()
    if atpm_solution.status != "optimal":
        raise RuntimeError(
            "Could not calculate ATPM using the notebook's initial constraints. "
            f"Solver status: {atpm_solution.status}"
        )
    atpm = float(atpm_solution.objective_value)
    return atpm


def solve_fba(model, tre1_state, pfk2_state, atpm, sucrose_uptake):
    """One FBA solve under a particular Boolean TRE1/PFK2 combination."""
    tre1 = check_reaction(model, "R06103_c")
    pfk2 = check_reaction(model, "R04779_c")
    ngam = check_reaction(model, "NGAM5")
    ext = check_reaction(model, "Ext37")
    bio = check_reaction(model, "BIO_drain")

    tre1.bounds = (args.enzyme_on_lb, 1000.0) if int(tre1_state) == 1 else (0.0, 0.0)
    pfk2.bounds = (args.enzyme_on_lb, 1000.0) if int(pfk2_state) == 1 else (0.0, 0.0)
    ngam.bounds = (atpm, 1000.0)
    ext.bounds = (-sucrose_uptake, -sucrose_uptake)
    bio.bounds = (0.0, 1000.0)

    model.objective = "BIO_drain"
    model.objective_direction = "max"
    solution = model.optimize()

    if solution.status != "optimal":
        raise RuntimeError(
            "FBA failed for TRE1={}, PFK2={}; solver status: {}".format(
                tre1_state, pfk2_state, solution.status
            )
        )

    sucrose_flux = float(solution.fluxes["Ext37"])
    t6p_flux = float(solution.fluxes["R06043_c"])

    return {
        "tre1": int(tre1_state),
        "pfk2": int(pfk2_state),
        "sucrose_flux": sucrose_flux,
        "t6p_flux": t6p_flux,
        "sucrose_state": int(abs(sucrose_flux) >= args.sucrose_threshold),
        "t6p_state": int(abs(t6p_flux) >= args.t6p_threshold),
        "growth": float(solution.objective_value),
        "solution": solution,
    }


def truth_table_rule(outputs, var_a="CYCD3", var_b="E2Fa"):
    """
    Convert output values indexed by (var_a, var_b) into BoolNet DNF syntax.
    outputs must contain keys (0,0), (0,1), (1,0), (1,1).
    """
    values = [int(outputs[(a, b)]) for a, b in itertools.product((0, 1), repeat=2)]
    if all(v == 0 for v in values):
        return "0"
    if all(v == 1 for v in values):
        return "1"

    terms = []
    for a, b in itertools.product((0, 1), repeat=2):
        if int(outputs[(a, b)]) != 1:
            continue
        literals = [
            var_a if a else f"!{var_a}",
            var_b if b else f"!{var_b}",
        ]
        terms.append("(" + " & ".join(literals) + ")")
    return " | ".join(terms) if terms else "0"


def make_network_rules(fba_map, condition, perturb_node, perturb_value):
    rules = dict(BASE_RULES)

    # FBA in the original notebook is called after calculating the next
    # TRE1/PFK2 values. Those next values are CYCD3_t and E2Fa_t unless
    # TRE1 or PFK2 is itself perturbed.
    sucrose_outputs = {}
    t6p_outputs = {}
    for cycd3, e2fa in itertools.product((0, 1), repeat=2):
        tre1_value = perturb_value if perturb_node == "TRE1" else cycd3
        pfk2_value = perturb_value if perturb_node == "PFK2" else e2fa
        row = fba_map[(int(tre1_value), int(pfk2_value))]
        sucrose_outputs[(cycd3, e2fa)] = row["sucrose_state"]
        t6p_outputs[(cycd3, e2fa)] = row["t6p_state"]

    rules["Sucrose"] = truth_table_rule(sucrose_outputs)
    rules["T6P"] = truth_table_rule(t6p_outputs)


    if condition in ("KO", "OE"):
        if perturb_node not in NODES:
            raise ValueError(
                f"Unknown perturbation node {perturb_node!r}. Choose from: {NODES}"
            )
        rules[perturb_node] = str(int(perturb_value))

    return rules


def write_boolnet_file(path, rules):
    lines = ["targets, functions"]
    for node in NODES:
        lines.append(f"{node}, {rules[node]}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def state_flux_row(model, state, fba_cache, atpm, sucrose_uptake, extra):
    tre1_state = int(state["TRE1"])
    pfk2_state = int(state["PFK2"])
    key = (tre1_state, pfk2_state)
    if key not in fba_cache:
        fba_cache[key] = solve_fba(
            model, tre1_state, pfk2_state, atpm, sucrose_uptake
        )
    result = fba_cache[key]
    row = dict(extra)
    row["TRE1"] = tre1_state
    row["PFK2"] = pfk2_state
    row["sucrose_flux"] = result["sucrose_flux"]
    row["T6P_flux"] = result["t6p_flux"]
    row["root_growth_objective"] = result["growth"]
    for reaction_id, flux in result["solution"].fluxes.items():
        row[reaction_id] = float(flux)
    return row


# ----------------------------------------------------------------------------
# Plotting (ported from the original CC-rMeCBM notebook)
# ----------------------------------------------------------------------------
CELL_CYCLE_N = 14  # first 14 NODES = cell-cycle; remaining 6 = carbon metabolism

# (start, end, colour, label) in x-index units, as in the original notebook.
DEFAULT_PHASE_REGIONS = [
    (0, 2, "#D9D9D9", "FR stage"),
    (2, 7, "#FFE699", "Transition stage"),
    (7, 11, "#C5E0B4", "Early SR stage"),
]

# (panel title, reactions in absolute-flux plot, reaction in log2FC plot,
#  take |flux| for log2FC?, original abs-plot ylim, original log2FC ylim)
FLUX_PANELS = [
    ("Root growth rate", ["BIO_drain"], "BIO_drain", False, (0.035, 0.0360), None),
    ("Sucrose synthase", ["R00806_c"], "R00806_c", True, (-0.001, 0.020), (-0.0015, 0.03)),
    ("Trehalose metabolism", ["R06103_c", "R06228_c", "R06043_c"], "R06103_c", True,
     (-0.001, 0.020), (-0.0015, 0.03)),
    ("Fructokinase", ["R03920_c"], "R03920_c", True, (0.92230, 0.92270), (-0.000015, 0.0003)),
    ("Glycolysis", ["R01518_c"], "R01518_c", True, None, (-0.0005, 0.01)),
    ("TCA cycle", ["R00014_m"], "R00014_m", True, (1.800, 1.840), (-0.0005, 0.01)),
]


def get_state_labels(df, myb_gene="MYB73"):
    """
    Apply exactly the cell-cycle phase-identification conditions and priority
    defined in the supplied R get_state_labels() function.

    df is a node x state DataFrame. The hybrid network uses CYCD3 where the
    R network uses CDKA_CYCD3. The myb_gene argument is retained for
    compatibility; the supplied R rules explicitly use MYB73.
    """
    labels = []

    # Map the R node name to the corresponding hybrid-model node.
    cycd_node = "CDKA_CYCD3" if "CDKA_CYCD3" in df.index else "CYCD3"

    required = [
        cycd_node, "SCF", "RBR", "E2Fa", "E2Fb", "E2Fc", "E2Fe",
        "MYB73", "MYB3R1", "CYCB1", "CDKB1", "CYCA2", "KRP3", "APC"
    ]
    missing = [node for node in required if node not in df.index]
    if missing:
        raise KeyError(f"Missing nodes required for phase classification: {missing}")

    # The R network has 14 cell-cycle nodes. Exclude the six hybrid
    # carbon-metabolism nodes from the all-zero test.
    cell_cycle_nodes = required

    for col in df.columns:
        s = df[col]

        # G1
        if (
            (
                int(s["CYCB1"]) == 0
                and int(s["CYCA2"]) == 0
                and int(s["MYB73"]) == 0
                and (
                    (
                        int(s["E2Fa"]) == 0
                        and int(s["E2Fb"]) == 0
                        and int(s["RBR"]) == 1
                    )
                    or (
                        (int(s["E2Fa"]) == 1 or int(s["E2Fb"]) == 1)
                        and int(s["RBR"]) == 1
                    )
                )
            )
            or all(int(s[node]) == 0 for node in cell_cycle_nodes)
            or (
                (
                    int(s["CYCB1"]) == 1
                    or int(s["CYCA2"]) == 1
                    or int(s["CDKB1"]) == 1
                )
                and int(s["APC"]) == 1
                and int(s["SCF"]) == 0
                and int(s["E2Fa"]) == 0
            )
        ):
            labels.append("G1")

        # G1/S
        elif (
            int(s["CYCB1"]) == 0
            and int(s["CYCA2"]) == 0
            and int(s[cycd_node]) == 1
            and int(s["RBR"]) == 0
            and int(s["E2Fa"]) == 0
            and int(s["E2Fb"]) == 0
            and int(s["E2Fc"]) == 0
            and int(s["MYB3R1"]) == 0
            and int(s["MYB73"]) == 0
        ):
            labels.append("G1/S")

        # S
        elif (
            int(s[cycd_node]) == 1
            and int(s["RBR"]) == 0
            and int(s["CYCB1"]) == 0
            and int(s["CYCA2"]) == 0
            and int(s["MYB3R1"]) == 0
            and int(s["MYB73"]) == 0
        ):
            labels.append("S")

        # G2
        elif (
            (
                int(s[cycd_node]) == 1
                and (
                    int(s["CDKB1"]) == 1
                    or int(s["CYCB1"]) == 1
                    or int(s["CYCA2"]) == 1
                )
            )
            or (
                int(s["RBR"]) == 0
                and (
                    int(s["E2Fa"]) == 1
                    or int(s["E2Fb"]) == 1
                )
            )
        ):
            labels.append("G2")

        # G2/M
        elif (
            (
                int(s["RBR"]) == 1
                and int(s[cycd_node]) == 0
                and (
                    int(s["CDKB1"]) == 0
                    or int(s["CYCB1"]) == 0
                    or int(s["CYCA2"]) == 0
                )
            )
            or (
                int(s["RBR"]) == 1
                and (
                    int(s["E2Fa"]) == 1
                    or int(s["E2Fb"]) == 1
                )
                and int(s["MYB3R1"]) == 1
            )
        ):
            labels.append("G2/M")

        # M
        elif (
            int(s[cycd_node]) == 0
            and int(s["E2Fb"]) == 0
            and int(s["E2Fa"]) == 0
            and int(s["CDKB1"]) == 1
            and (
                int(s["CYCB1"]) == 1
                or int(s["CYCA2"]) == 1
            )
        ):
            labels.append("M")

        else:
            labels.append("Unclassified")

    return labels
def developmental_stage(phase):
    """Map cell-cycle phases to cassava-root developmental stages."""
    if phase == "G1":
        return "FR"
    if phase in ("G1/S", "S"):
        return "Transition"
    return "Early SR"


def add_stage_row(ax, x, phase_labels):
    """Place developmental-stage labels beneath T-state labels."""
    if not phase_labels:
        return
    for xi, phase in zip(x, phase_labels):
        ax.text(xi, -0.2, phase,
                transform=ax.get_xaxis_transform(), ha="center", va="top",
                fontsize=7, clip_on=False)


def find_start_index(labels):
    """Index of the first state of the highest-priority phase (G1 > G1/S > ... > M)."""
    for phase in ["G1", "G1/S", "S", "G2", "G2/M", "M"]:
        for idx, label in enumerate(labels):
            if label == phase:
                return idx
    return 0



def regions_from_phase_labels(labels):
    """Build FR / transition / Early SR shading from the actual phase labels."""
    if not labels:
        return []
    colours = {"FR": "#D9D9D9", "Transition": "#FFE699", "Early SR": "#C5E0B4"}
    stages = [developmental_stage(label) for label in labels]
    regions = []
    start = 0
    for i in range(1, len(stages) + 1):
        if i == len(stages) or stages[i] != stages[start]:
            stage = stages[start]
            regions.append((start - 0.5, i - 0.5, colours[stage], f"{stage} stage"))
            start = i
    return regions


def parse_phase_regions(spec, period):
    """'auto' -> notebook regions if period==11; 'none'; or '0:2,2:7,7:11'."""
    if spec == "none":
        return []
    if spec == "auto":
        return list(DEFAULT_PHASE_REGIONS) if period == 11 else []
    colours = [r[2] for r in DEFAULT_PHASE_REGIONS]
    names = [r[3] for r in DEFAULT_PHASE_REGIONS]
    regions = []
    for i, chunk in enumerate(spec.split(",")):
        a, b = chunk.split(":")
        regions.append((float(a), float(b), colours[i % 3], names[i % 3]))
    return regions


def _save(fig, base, formats, dpi):
    paths = []
    for fmt in formats:
        p = base.with_suffix("." + fmt)
        fig.savefig(p, dpi=dpi, bbox_inches="tight")
        paths.append(p)
    return paths


def plot_attractor_heatmap(att, labels, perturb_node, condition, title=None):
    """att: node x state DataFrame (index=NODES, columns=T1..Tn). Returns Figure."""
    import matplotlib.pyplot as plt
    import matplotlib.colors as mcolors
    import seaborn as sns

    num_states, num_genes = att.shape[1], att.shape[0]
    col_w, row_h = 0.4, 0.25
    left_margin, right_margin, top_margin, bottom_margin = 3.5, 0.5, 1.0, 1.0
    fig_w = num_states * col_w + left_margin + right_margin
    fig_h = num_genes * row_h + top_margin + bottom_margin
    fig = plt.figure(figsize=(fig_w, fig_h))
    ax = fig.add_axes([left_margin / fig_w, bottom_margin / fig_h,
                       (num_states * col_w) / fig_w, (num_genes * row_h) / fig_h])

    cmap = mcolors.ListedColormap(["#FFFFFF", "#595959"])
    sns.heatmap(att, cmap=cmap, cbar=False, linewidths=0.5, linecolor="#EFEFEF",
                ax=ax, vmin=0, vmax=1)

    # Display the hybrid-model node CYCD3 using the biological label
    # CDKA-CYCD3, while retaining CYCD3 internally for BoolNet/FBA rules.
    display_node_labels = [
        "CDKA-CYCD3" if tick.get_text() == "CYCD3" else tick.get_text()
        for tick in ax.get_yticklabels()
    ]
    ax.set_yticklabels(display_node_labels, rotation=0)

    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_edgecolor("black")
        spine.set_linewidth(1.0)

    total_w = num_states * col_w

    def group_label(y0, y1, text):
        ym = (y0 + y1) / 2
        lx, tx, cap = -1.0 / total_w, -1.3 / total_w, 0.1 / total_w
        tr = ax.get_yaxis_transform()
        ax.plot([lx, lx], [y0, y1], color="black", lw=1.0, transform=tr, clip_on=False)
        ax.plot([lx - cap, lx + cap], [y0, y0], color="black", lw=1.0, transform=tr, clip_on=False)
        ax.plot([lx - cap, lx + cap], [y1, y1], color="black", lw=1.0, transform=tr, clip_on=False)
        ax.text(tx, ym, text, transform=tr, rotation=90, ha="center", va="center",
                fontsize=10, clip_on=False)

    group_label(0.1, CELL_CYCLE_N - 0.1, "Cell Cycle")
    group_label(CELL_CYCLE_N + 0.1, num_genes - 0.1, "Carbon Metabolism")

    for i, label in enumerate(labels):
        ax.text(i + 0.5, num_genes + 0.8, label, ha="center", va="bottom",
                fontsize=9, color="black")

    ax.xaxis.set_ticks_position("top")
    plt.setp(ax.get_xticklabels(), rotation=0)

    highlight = "red" if condition == "KO" else "green"
    for tick in ax.get_yticklabels():
        if perturb_node and tick.get_text() == perturb_node:
            tick.set_color(highlight)
            tick.set_fontweight("bold")

    ax.set_xlabel("Fixed-point attractor" if num_states == 1 else "Limit cycle attractor",
                  labelpad=20, fontweight="bold", fontsize=11)
    ax.text(-1.7 / total_w, num_genes / 2, "Components", transform=ax.get_yaxis_transform(),
            rotation=90, fontweight="bold", fontsize=11, ha="center", va="center")
    if title:
        fig.suptitle(title, fontsize=10, y=1.02)
    return fig


def _add_phase_background(ax, regions):
    for start, end, colour, _ in regions:
        ax.axvspan(start, end, alpha=0.3, color=colour)


def _phase_legend(fig, regions):
    import matplotlib.patches as mpatches
    if not regions:
        return
    handles = [mpatches.Patch(color=c, alpha=0.3, label=n) for _, _, c, n in regions]
    fig.legend(handles=handles, loc="lower center", ncol=len(handles), frameon=False)


def plot_flux_panels(flux, tlabels, regions, original_ylim=False, title=None, phase_labels=None):
    """Absolute flux vs state (original cell 11). flux: reaction x state DataFrame."""
    import numpy as np
    import matplotlib.pyplot as plt

    x = np.arange(len(tlabels))
    fig, axes = plt.subplots(len(FLUX_PANELS), 1, figsize=(5, 14))
    styles = ["-", "--", ":"]
    for ax, (name, rxns, _, _, ylim_abs, _) in zip(axes, FLUX_PANELS):
        for k, rxn in enumerate(rxns):
            if rxn not in flux.index:
                print(f"  [plot] reaction {rxn} not found; skipped in '{name}'")
                continue
            ax.plot(x, np.abs(flux.loc[rxn].values), marker="o", color="black",
                    linestyle=styles[k % 3], label=rxn)
        _add_phase_background(ax, regions)
        ax.set_title(name)
        ax.set_ylabel("Flux levels")
        ax.set_xticks(x)
        ax.set_xticklabels(tlabels, fontsize=7)
        if ax is axes[-1] and phase_labels:
            add_stage_row(ax, x, phase_labels)
            ax.set_xlabel("Cell-cycle stage / developmental stage", labelpad=20)
        if len(rxns) > 1:
            ax.legend(fontsize=7, frameon=False)
        if original_ylim and ylim_abs is not None:
            ax.set_ylim(ylim_abs)
    if title:
        fig.suptitle(title, fontsize=10)
    _phase_legend(fig, regions)
    fig.tight_layout(rect=[0, 0.08, 1, 0.98])
    return fig


def plot_flux_log2fc(flux, tlabels, regions, epsilon=1.0, original_ylim=False, title=None, phase_labels=None):
    """log2 fold-change of flux relative to the first state (original cell 12)."""
    import numpy as np
    import matplotlib.pyplot as plt
    import matplotlib.ticker as mticker

    x = np.arange(len(tlabels))
    fig, axes = plt.subplots(len(FLUX_PANELS), 1, figsize=(5, 14), sharex=True)
    for ax, (name, _, rxn, use_abs, _, ylim_fc) in zip(axes, FLUX_PANELS):
        if rxn not in flux.index:
            print(f"  [plot] reaction {rxn} not found; skipped in '{name}'")
            continue
        row = flux.loc[rxn].astype(float).values
        if use_abs:
            row = np.abs(row)
        fc = np.log2((row + epsilon) / (row[0] + epsilon))
        ax.plot(x, fc, marker="o", color="black")
        _add_phase_background(ax, regions)
        ax.axhline(0, linestyle="--", linewidth=1)
        ax.set_title(name)
        ax.set_ylabel("log2FC of flux" if use_abs else "log2FC of growth rate")
        ax.yaxis.set_major_formatter(mticker.FormatStrFormatter("%.4f"))
        if original_ylim and ylim_fc is not None:
            ax.set_ylim(ylim_fc)
    axes[-1].set_xticks(x)
    axes[-1].set_xticklabels(tlabels, fontsize=7)
    if phase_labels:
        add_stage_row(axes[-1], x, phase_labels)
        axes[-1].set_xlabel("Cell-cycle stage / developmental stage", labelpad=20)
    if title:
        fig.suptitle(title, fontsize=10)
    _phase_legend(fig, regions)
    fig.tight_layout(rect=[0, 0.08, 1, 0.98])
    return fig


def make_plots(outdir, perturb_node, condition, opts):
    """Read attractors.csv / attractor_fluxes.csv and write all figures."""
    import matplotlib
    if not opts.show:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    att_path = outdir / "attractors.csv"
    flux_path = outdir / "attractor_fluxes.csv"
    if not att_path.exists():
        print("No attractors.csv found; skipping plots.")
        return
    attractors = pd.read_csv(att_path)
    fluxes = pd.read_csv(flux_path) if flux_path.exists() else pd.DataFrame()
    plot_dir = outdir / "plots"
    plot_dir.mkdir(exist_ok=True)
    formats = [f.strip() for f in opts.plot_formats.split(",") if f.strip()]
    tag = condition if not perturb_node else f"{condition}_{perturb_node}"

    for aid, grp in attractors.groupby("attractor_id"):
        grp = grp.sort_values("state_in_cycle").reset_index(drop=True)
        att = grp[NODES].T.astype(int)                    # nodes x states
        att.columns = [f"T{i + 1}" for i in range(att.shape[1])]
        period = att.shape[1]

        # Rotate so the cycle starts at G1 (as in the notebook); apply the
        # same rotation to the flux table so both figures line up.
        start = 0 if opts.no_rotate else find_start_index(get_state_labels(att))
        order = list(range(start, period)) + list(range(0, start))
        att_sorted = att.iloc[:, order].copy()
        att_sorted.columns = [f"T{i + 1}" for i in range(period)]
        labels = get_state_labels(att_sorted)
        frac = grp["basin_fraction"].iloc[0]
        title = f"{tag} | attractor {aid} | period {period} | basin {frac:.2%}"

        fig = plot_attractor_heatmap(att_sorted, labels, perturb_node, condition, title)
        _save(fig, plot_dir / f"attractor{aid}_heatmap_{tag}", formats, opts.dpi)
        if opts.show:
            plt.show()
        plt.close(fig)

        if fluxes.empty:
            continue
        fl = fluxes[fluxes["attractor_id"] == aid].sort_values("state_in_cycle")
        fl = fl.reset_index(drop=True).iloc[order].reset_index(drop=True)
        rxn_cols = [c for c in fl.columns if c not in
                    {"attractor_id", "state_in_cycle", "basin_size", "basin_fraction",
                     "TRE1", "PFK2", "sucrose_flux", "T6P_flux", "root_growth_objective"}
                    and c not in NODES]
        flux = fl[rxn_cols].T
        flux.columns = [f"T{i + 1}" for i in range(period)]
        regions = regions_from_phase_labels(labels) if opts.phase_regions == 'auto' else parse_phase_regions(opts.phase_regions, period)

        fig = plot_flux_panels(flux, list(flux.columns), regions, opts.original_ylim, title, labels)
        _save(fig, plot_dir / f"attractor{aid}_flux_{tag}", formats, opts.dpi)
        if opts.show:
            plt.show()
        plt.close(fig)

        fig = plot_flux_log2fc(flux, list(flux.columns), regions, opts.log2fc_epsilon,
                               opts.original_ylim, title, labels)
        _save(fig, plot_dir / f"attractor{aid}_flux_log2FC_{tag}", formats, opts.dpi)
        if opts.show:
            plt.show()
        plt.close(fig)

    print(f"Plots written to: {plot_dir}")


def main():
    global args
    parser = argparse.ArgumentParser(
        description="Find synchronous hybrid CC-rMeCBM–FBA attractors using BoolNet."
    )
    parser.add_argument("--sbml", default="Model-rMeCBM_KU50_RBR3M.xml",
                        help="Path to the cassava-root SBML model.")
    parser.add_argument("--outdir", default="1-CC-rMeCBM_synchronous_results",
                        help="Output directory.")
    parser.add_argument("--condition", choices=["WT", "KO", "OE"], default="WT")
    parser.add_argument("--node", default=None,
                        help="Node to perturb for KO/OE, e.g. TRE1, PFK2, T6P.")
    parser.add_argument("--sucrose-uptake", type=float, default=0.9395)
    parser.add_argument("--enzyme-on-lb", type=float, default=1e-2,
                        help="Minimum flux for Boolean-ON TRE1/PFK2 reactions; default 1e-2.")
    parser.add_argument("--root-growth-rate", type=float, default=0.0358)
    parser.add_argument("--t6p-threshold", type=float, default=1e-7)
    parser.add_argument("--sucrose-threshold", type=float, default=1e-7)
    parser.add_argument("--solver", default="glpk")
    parser.add_argument("--r-script", default=None,
                        help="Path to 1-CC-rMeCBM_synchronous.R; defaults to beside this script.")
    plot = parser.add_argument_group("plotting (ported from the original notebook)")
    plot.add_argument("--no-plots", action="store_true", help="Skip all figures.")
    plot.add_argument("--plot-only", action="store_true",
                      help="Re-draw figures from existing CSVs in --outdir (no FBA / BoolNet).")
    plot.add_argument("--show", action="store_true", help="Also open figures interactively.")
    plot.add_argument("--plot-formats", default="png", help="Comma list, e.g. png,pdf.")
    plot.add_argument("--dpi", type=int, default=300)
    plot.add_argument("--no-rotate", action="store_true",
                      help="Keep BoolNet's attractor order instead of starting at G1.")
    plot.add_argument("--phase-regions", default="auto",
                      help="'auto' (notebook FR/Transition/SR shading when period==11), "
                           "'none', or custom like '0:2,2:7,7:11'.")
    plot.add_argument("--log2fc-epsilon", type=float, default=1.0,
                      help="Pseudo-count in the log2FC plot (notebook used 1).")
    plot.add_argument("--original-ylim", action="store_true",
                      help="Use the fixed y-limits hard-coded in the notebook (WT-tuned).")
    args = parser.parse_args()

    if args.enzyme_on_lb <= 0:
        parser.error("--enzyme-on-lb must be > 0; use node OFF to force reaction flux to zero.")
    if args.condition in ("KO", "OE") and not args.node:
        parser.error("--node is required when --condition is KO or OE.")
    if args.node is not None and args.node not in NODES:
        parser.error(f"Unknown --node {args.node!r}. Allowed nodes: {', '.join(NODES)}")
    perturb_value = 0 if args.condition == "KO" else 1 if args.condition == "OE" else None
    perturb_node = args.node if args.condition in ("KO", "OE") else None

    sbml_path = Path(args.sbml).expanduser().resolve()
    if not args.plot_only and not sbml_path.exists():
        parser.error(f"SBML file not found: {sbml_path}")

    outdir = Path(args.outdir).expanduser().resolve()
    outdir.mkdir(parents=True, exist_ok=True)

    if args.plot_only:
        make_plots(outdir, perturb_node, args.condition, args)
        return

    
    # Set the default solver BEFORE loading the SBML model.
    import cobra

    cobra.Configuration().solver = args.solver

    model = read_sbml_model(str(sbml_path))

    # Explicitly set the solver again after loading.
    model.solver = args.solver

    atpm = prepare_model(
        model,
        args.solver,
        args.sucrose_uptake,
        args.root_growth_rate
    )

    # The FBA constraints in the supplied notebook depend on TRE1 and PFK2.
    # Only four distinct FBA optimisations are required for the feedback table.
    fba_map = {}
    fba_cache = {}
    for tre1_state, pfk2_state in itertools.product((0, 1), repeat=2):
        result = solve_fba(
            model, tre1_state, pfk2_state, atpm, args.sucrose_uptake
        )
        fba_map[(tre1_state, pfk2_state)] = result
        fba_cache[(tre1_state, pfk2_state)] = result

    pd.DataFrame([
        {k: v for k, v in value.items() if k != "solution"}
        for _, value in sorted(fba_map.items())
    ]).to_csv(outdir / "fba_feedback_map.csv", index=False)

    rules = make_network_rules(
        fba_map, args.condition, perturb_node, perturb_value
    )
    network_path = outdir / "1-CC-rMeCBM_synchronous_network.bn"
    write_boolnet_file(network_path, rules)

    initial = dict(INITIAL_STATE)
    if perturb_node:
        initial[perturb_node] = int(perturb_value)
    initial_df = pd.DataFrame([[initial[n] for n in NODES]], columns=NODES)
    initial_path = outdir / "initial_state.csv"
    initial_df.to_csv(initial_path, index=False)

    r_script = (
        Path(args.r_script).expanduser().resolve()
        if args.r_script
        else Path(__file__).with_name("1-CC-rMeCBM_synchronous.R").resolve()
    )
    if not r_script.exists():
        raise FileNotFoundError(f"R script not found: {r_script}")
    import os
    rscript_exe = "/Library/Frameworks/R.framework/Resources/bin/Rscript"
    if not os.path.exists(rscript_exe):
        rscript_exe = "/usr/local/bin/Rscript"
    if not os.path.exists(rscript_exe):
        rscript_exe = "/opt/homebrew/bin/Rscript"
    if not os.path.exists(rscript_exe):
        rscript_exe = shutil.which("Rscript")
    if not rscript_exe:
        raise RuntimeError(
            "Rscript was not found in PATH. Install R and ensure Rscript is accessible."
        )

    cmd = [
        rscript_exe, str(r_script), str(network_path),
        str(initial_path), str(outdir)
    ]
    print("Running BoolNet:", " ".join(cmd))
    subprocess.run(cmd, check=True)

    attractors_path = outdir / "attractors.csv"
    trajectory_path = outdir / "trajectory_from_initial.csv"
    if not attractors_path.exists():
        raise RuntimeError("BoolNet did not create attractors.csv.")

    attractor_states = pd.read_csv(attractors_path)
    flux_rows = []
    if not attractor_states.empty:
        for _, row in attractor_states.iterrows():
            state = {n: int(row[n]) for n in NODES}
            extra = {
                "attractor_id": int(row["attractor_id"]),
                "state_in_cycle": int(row["state_in_cycle"]),
                "basin_size": int(row["basin_size"]),
                "basin_fraction": float(row["basin_fraction"]),
            }
            flux_rows.append(
                state_flux_row(
                    model, state, fba_cache, atpm, args.sucrose_uptake, extra
                )
            )
    pd.DataFrame(flux_rows).to_csv(
        outdir / "attractor_fluxes.csv", index=False
    )

    if trajectory_path.exists():
        trajectory = pd.read_csv(trajectory_path)
        trajectory_flux_rows = []
        for _, row in trajectory.iterrows():
            state = {n: int(row[n]) for n in NODES}
            extra = {"step": int(row["step"])}
            trajectory_flux_rows.append(
                state_flux_row(
                    model, state, fba_cache, atpm, args.sucrose_uptake, extra
                )
            )
        pd.DataFrame(trajectory_flux_rows).to_csv(
            outdir / "trajectory_fluxes.csv", index=False
        )

    run_info = {
        "sbml": str(sbml_path),
        "condition": args.condition,
        "perturb_node": perturb_node,
        "perturb_value": perturb_value,
        "sucrose_uptake": args.sucrose_uptake,
        "enzyme_on_lb": args.enzyme_on_lb,
        "root_growth_rate": args.root_growth_rate,
        "ATPM": atpm,
        "t6p_threshold": args.t6p_threshold,
        "sucrose_threshold": args.sucrose_threshold,
        "solver": args.solver,
        "nodes": NODES,
        "boolnet_network": str(network_path),
        "assumption": (
            "FBA feedback depends only on TRE1/PFK2 under fixed parameters; "
            "metabolite rules are derived from the four FBA combinations. "
            "IMPORTANT: with Ext37 fixed to -sucrose_uptake, the current "
            "Sucrose activity rule is expected to be always ON and is not a "
            "dynamic sucrose-availability signal."
        ),
        "update_semantics": "synchronous",
    }
    (outdir / "run_info.json").write_text(
        json.dumps(run_info, indent=2), encoding="utf-8"
    )

    if not args.no_plots:
        make_plots(outdir, perturb_node, args.condition, args)

    print("\nCompleted.")
    print(f"Results directory: {outdir}")
    for filename in [
        "attractor_summary.csv", "attractors.csv", "attractor_fluxes.csv",
        "trajectory_from_initial.csv", "trajectory_fluxes.csv",
        "fba_feedback_map.csv", "1-CC-rMeCBM_synchronous_network.bn", "run_info.json"
    ]:
        path = outdir / filename
        if path.exists():
            print(f"  {filename}")


if __name__ == "__main__":
    main()
