"""
2D plan view and side view plotting for crystal planes and bicrystals.

Implements visual encoding standards from MATH_SPEC §13.5, FEATURES.md F04/F12.
"""
from __future__ import annotations

import matplotlib
matplotlib.use("Agg")  # Non-interactive backend for headless testability
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
import numpy as np

from lattice_generator.viz.palettes import (
    COINCIDENT_COLOR,
    GRAIN1_COLOR,
    GRAIN2_COLOR,
    get_color_for_label,
    get_color_for_layer,
    get_shape_for_label,
)


def plot_plan_view(
    u: np.ndarray,
    v: np.ndarray,
    layer_keys: list[int] | np.ndarray,
    stacking_labels: list[str] | None = None,
    grain_ids: np.ndarray | None = None,
    coincident_mask: np.ndarray | None = None,
    v1_2d: np.ndarray | None = None,
    v2_2d: np.ndarray | None = None,
    csl_v1_2d: np.ndarray | None = None,
    csl_v2_2d: np.ndarray | None = None,
    title: str = "In-Plane Projection (Plan View)",
    ax: plt.Axes | None = None,
    figsize: tuple[float, float] = (8.0, 7.0),
    u_crystal_dir: str = "",
    v_crystal_dir: str = "",
    crystal_axes: dict | None = None,
    v1_label: str = "",
    v2_label: str = "",
    hkl: tuple[int, int, int] | None = None,
    d_hkl: float | None = None,
    rho_hkl: float | None = None,
    metadata_box: str | None = None,
    sigma: int | None = None,
    theta_deg: float | None = None,
    axis_str: str = "",
    boundary_type: str = "",
) -> plt.Figure:
    """
    Generate 2D plan view of crystal planes or bicrystal interfaces.

    Args:
        u: 1D array of horizontal in-plane coordinates (units of a).
        v: 1D array of vertical in-plane coordinates (units of a).
        layer_keys: 1D array/list of layer indices.
        stacking_labels: Optional list of stacking labels ('A', 'B', 'C', ...).
        grain_ids: Optional 1D array of grain IDs (1 or 2). If None, treated as single crystal.
        coincident_mask: Optional boolean array marking coincident CSL sites.
        v1_2d: Optional 2D primitive vector 1 (u1, v1).
        v2_2d: Optional 2D primitive vector 2 (u2, v2).
        csl_v1_2d: Optional 2D CSL cell vector 1.
        csl_v2_2d: Optional 2D CSL cell vector 2.
        title: Plot title.
        ax: Optional Matplotlib Axes to draw into.
        figsize: Figure dimensions (width, height) in inches.
        u_crystal_dir: Crystallographic direction string for u axis (e.g., '[0 1 -1]').
        v_crystal_dir: Crystallographic direction string for v axis (e.g., '[-2 1 1]').
        crystal_axes: Dict of projected cubic axes {'[100]': (u, v), ...}.
        v1_label: Direction/name label for in-plane vector v1.
        v2_label: Direction/name label for in-plane vector v2.
        hkl: Plane Miller indices (h, k, l).
        d_hkl: Interplanar spacing in units of a.
        rho_hkl: Planar density in units of a^-2.
        metadata_box: Additional informational text to display in info box.

    Returns:
        Matplotlib Figure object.
    """
    if ax is None:
        fig, ax = plt.subplots(figsize=figsize)
    else:
        fig = ax.figure

    u_arr = np.asarray(u, dtype=np.float64)
    v_arr = np.asarray(v, dtype=np.float64)
    n_atoms = len(u_arr)

    if grain_ids is None:
        # Single crystal mode: color AND marker determined solely by stacking label.
        # Every atom with the same letter (A, B, C…) gets the same color and marker,
        # regardless of its absolute layer index.  One legend entry per unique letter.
        unique_keys = sorted(list(set(layer_keys)))

        if stacking_labels is not None and len(stacking_labels) == len(unique_keys):
            # Build a per-atom label array aligned with u_arr / v_arr
            key_to_label: dict[int, str] = {
                key: stacking_labels[i] for i, key in enumerate(unique_keys)
            }
            atom_labels = np.array(
                [key_to_label.get(k, "A") for k in layer_keys], dtype=object
            )

            # Group by unique stacking letter and plot once per letter
            seen_letters: set[str] = set()
            for letter in [key_to_label[k] for k in unique_keys]:
                if letter in seen_letters:
                    continue
                seen_letters.add(letter)
                mask = atom_labels == letter
                ax.scatter(
                    u_arr[mask],
                    v_arr[mask],
                    c=get_color_for_label(letter),
                    marker=get_shape_for_label(letter),
                    s=60,
                    alpha=0.85,
                    edgecolors="black",
                    linewidths=0.5,
                    label=f"Layer {letter}",
                    zorder=3,
                )
        else:
            # Fallback: no stacking labels available → color by layer key index
            for i, key in enumerate(unique_keys):
                mask = np.array([k == key for k in layer_keys])
                ax.scatter(
                    u_arr[mask],
                    v_arr[mask],
                    c=get_color_for_layer(key),
                    marker="o",
                    s=60,
                    alpha=0.85,
                    edgecolors="black",
                    linewidths=0.5,
                    label=f"Layer {key}",
                    zorder=3,
                )
    else:
        # Bicrystal mode per MATH_SPEC §13.5
        g_ids = np.asarray(grain_ids, dtype=np.int64)

        # Grain 1: filled black markers
        m1 = g_ids == 1
        if np.any(m1):
            ax.scatter(
                u_arr[m1],
                v_arr[m1],
                c=GRAIN1_COLOR,
                marker="o",
                s=50,
                alpha=0.8,
                label="Grain 1 (Reference)",
                zorder=3,
            )

        # Grain 2: open blue markers
        m2 = g_ids == 2
        if np.any(m2):
            ax.scatter(
                u_arr[m2],
                v_arr[m2],
                facecolors="none",
                edgecolors=GRAIN2_COLOR,
                marker="o",
                s=60,
                linewidths=1.5,
                alpha=0.9,
                label="Grain 2 (Rotated)",
                zorder=4,
            )

        # Coincident CSL sites (if present)
        if coincident_mask is not None and np.any(coincident_mask):
            ax.scatter(
                u_arr[coincident_mask],
                v_arr[coincident_mask],
                c=COINCIDENT_COLOR,
                marker="s",
                s=90,
                edgecolors="black",
                linewidths=1.0,
                label="Coincident CSL Site",
                zorder=5,
            )

    # Mark origin atom nearest to u=0, v=0 with a star
    if n_atoms > 0:
        dist_sq = u_arr * u_arr + v_arr * v_arr
        nearest_idx = int(np.argmin(dist_sq))
        ax.scatter(
            [u_arr[nearest_idx]],
            [v_arr[nearest_idx]],
            c="gold",
            marker="*",
            s=220,
            edgecolors="black",
            linewidths=1.2,
            label="Origin Atom",
            zorder=10,
        )

    # Draw 2D primitive unit cell parallelogram if provided
    if v1_2d is not None and v2_2d is not None:
        p0 = np.array([0.0, 0.0])
        p1 = np.asarray(v1_2d, dtype=np.float64)[:2]
        p2 = p1 + np.asarray(v2_2d, dtype=np.float64)[:2]
        p3 = np.asarray(v2_2d, dtype=np.float64)[:2]
        cell_poly = Polygon(
            [p0, p1, p2, p3],
            closed=True,
            fill=False,
            edgecolor="#2ca02c",
            linestyle="--",
            linewidth=2.0,
            label="2D Primitive Cell",
            zorder=2,
        )
        ax.add_patch(cell_poly)

        len_v1 = float(np.linalg.norm(p1))
        len_v2 = float(np.linalg.norm(p3))
        lbl_v1 = f"{v1_label} ({len_v1:.3f}a)" if v1_label else f"$v_1$ ({len_v1:.3f}a)"
        lbl_v2 = f"{v2_label} ({len_v2:.3f}a)" if v2_label else f"$v_2$ ({len_v2:.3f}a)"

        ax.text(
            p1[0] * 0.5,
            p1[1] * 0.5 - 0.05,
            lbl_v1,
            color="#2ca02c",
            fontsize=9,
            fontweight="bold",
            ha="center",
            va="top",
            zorder=7,
        )
        ax.text(
            p3[0] * 0.5 - 0.05,
            p3[1] * 0.5,
            lbl_v2,
            color="#2ca02c",
            fontsize=9,
            fontweight="bold",
            ha="right",
            va="center",
            zorder=7,
        )

    # Draw CSL 2D unit cell parallelogram if provided
    if csl_v1_2d is not None and csl_v2_2d is not None:
        c0 = np.array([0.0, 0.0])
        c1 = np.asarray(csl_v1_2d, dtype=np.float64)[:2]
        c2 = c1 + np.asarray(csl_v2_2d, dtype=np.float64)[:2]
        c3 = np.asarray(csl_v2_2d, dtype=np.float64)[:2]
        csl_poly = Polygon(
            [c0, c1, c2, c3],
            closed=True,
            fill=False,
            edgecolor="#d62728",
            linestyle="--",
            linewidth=2.0,
            label="CSL 2D Cell",
            zorder=2,
        )
        ax.add_patch(csl_poly)

    # CSL text box in upper right
    if sigma is not None:
        csl_box_lines = [
            f"$\\Sigma$: {sigma}",
        ]
        if theta_deg is not None:
            csl_box_lines.append(f"Misorientation: {theta_deg:.2f}° about [{axis_str}]" if axis_str else f"Misorientation: {theta_deg:.2f}°")
        if boundary_type:
            csl_box_lines.append(f"Boundary type: {boundary_type}")
        csl_box_lines.append(f"CSL density: 1/{sigma}")

        ax.text(
            0.03,
            0.96,
            "\n".join(csl_box_lines),
            transform=ax.transAxes,
            fontsize=9,
            verticalalignment="top",
            horizontalalignment="left",
            bbox=dict(boxstyle="round,pad=0.5", facecolor="#fff5f5", alpha=0.9, edgecolor="#d62728"),
            zorder=8,
        )

    # Draw arrows for [100], [010], [001] projections if provided
    if crystal_axes and n_atoms > 0:
        u_min, u_max = float(np.min(u_arr)), float(np.max(u_arr))
        v_min, v_max = float(np.min(v_arr)), float(np.max(v_arr))
        span_u = max(u_max - u_min, 1.0)
        span_v = max(v_max - v_min, 1.0)
        u_base = u_min + 0.12 * span_u
        v_base = v_max - 0.28 * span_v
        arrow_scale = 0.10 * min(span_u, span_v)

        for axis_name in ["[100]", "[010]", "[001]"]:
            if axis_name in crystal_axes:
                comp = crystal_axes[axis_name]
                if isinstance(comp, (tuple, list, np.ndarray)) and len(comp) >= 2:
                    uc, vc = float(comp[0]), float(comp[1])
                    if uc * uc + vc * vc > 1e-6:
                        u_tip = u_base + arrow_scale * uc
                        v_tip = v_base + arrow_scale * vc
                        ax.annotate(
                            "",
                            xy=(u_tip, v_tip),
                            xytext=(u_base, v_base),
                            arrowprops=dict(arrowstyle="->", color="purple", lw=1.8, shrinkA=0, shrinkB=0),
                            zorder=6,
                        )
                        ax.text(
                            u_tip + 0.01 * span_u,
                            v_tip + 0.01 * span_v,
                            axis_name,
                            color="purple",
                            fontsize=9,
                            fontweight="bold",
                            zorder=6,
                        )
                    else:
                        ax.text(
                            u_base,
                            v_base - 0.04 * span_v,
                            rf"{axis_name} $\odot$ normal",
                            color="purple",
                            fontsize=8,
                            fontweight="bold",
                            zorder=6,
                        )

    # Information box: (hkl), d_hkl, rho_hkl
    info_lines = []
    if hkl is not None:
        info_lines.append(f"Plane: ({hkl[0]} {hkl[1]} {hkl[2]})")
    if d_hkl is not None:
        info_lines.append(rf"$d_{{hkl}}$: {d_hkl:.4f} $a$")
    if rho_hkl is not None:
        info_lines.append(rf"$\rho_{{hkl}}$: {rho_hkl:.4f} $a^{{-2}}$")
    if metadata_box is not None:
        info_lines.append(metadata_box)

    if info_lines:
        ax.text(
            0.03,
            0.04,
            "\n".join(info_lines),
            transform=ax.transAxes,
            fontsize=9,
            verticalalignment="bottom",
            bbox=dict(boxstyle="round,pad=0.5", facecolor="white", alpha=0.9, edgecolor="gray"),
            zorder=8,
        )

    # Scale bar of length 1.0a in lower right
    if n_atoms > 0:
        u_min, u_max = float(np.min(u_arr)), float(np.max(u_arr))
        v_min, v_max = float(np.min(v_arr)), float(np.max(v_arr))
        span_u = max(u_max - u_min, 1.0)
        span_v = max(v_max - v_min, 1.0)
        sb_x1 = u_max - 0.05 * span_u
        sb_x0 = sb_x1 - 1.0
        sb_y = v_min + 0.06 * span_v

        ax.plot([sb_x0, sb_x1], [sb_y, sb_y], color="black", lw=3.0, solid_capstyle="butt", zorder=9)
        ax.text(
            (sb_x0 + sb_x1) * 0.5,
            sb_y + 0.02 * span_v,
            "1.0 a",
            ha="center",
            va="bottom",
            fontsize=9,
            fontweight="bold",
            color="black",
            zorder=9,
        )

    ax.set_aspect("equal", adjustable="datalim")
    if u_crystal_dir:
        ax.set_xlabel(rf"$u$ along {u_crystal_dir} ($a$)", fontsize=11)
    else:
        ax.set_xlabel(r"In-Plane Coordinate $u$ ($a$)", fontsize=11)

    if v_crystal_dir:
        ax.set_ylabel(rf"$v$ along {v_crystal_dir} ($a$)", fontsize=11)
    else:
        ax.set_ylabel(r"In-Plane Coordinate $v$ ($a$)", fontsize=11)

    ax.set_title(title, fontsize=12, fontweight="bold")
    ax.grid(True, linestyle=":", alpha=0.5)

    if n_atoms > 0:
        # Place legend in lower-right so it never collides with the upper-left CSL box
        # or upper-left crystal axis arrows.
        ax.legend(loc="lower right", framealpha=0.9, fontsize=9)

    fig.tight_layout()
    return fig


def plot_side_view(
    u: np.ndarray,
    signed_distances: np.ndarray,
    grain_ids: np.ndarray | None = None,
    title: str = "Side View (Tilt View)",
    ax: plt.Axes | None = None,
    figsize: tuple[float, float] = (8.0, 5.0),
) -> plt.Figure:
    """
    Generate side view (edge-on view) showing atomic layers and interface boundary.

    Args:
        u: 1D array of horizontal in-plane coordinates (units of a).
        signed_distances: 1D array of signed perpendicular distances d (units of a).
        grain_ids: Optional 1D array of grain IDs (1 or 2).
        title: Plot title.
        ax: Optional Matplotlib Axes.
        figsize: Figure dimensions in inches.

    Returns:
        Matplotlib Figure object.
    """
    if ax is None:
        fig, ax = plt.subplots(figsize=figsize)
    else:
        fig = ax.figure

    u_arr = np.asarray(u, dtype=np.float64)
    d_arr = np.asarray(signed_distances, dtype=np.float64)

    if grain_ids is not None:
        g_ids = np.asarray(grain_ids, dtype=np.int64)
        m1 = g_ids == 1
        m2 = g_ids == 2
        if np.any(m1):
            ax.scatter(u_arr[m1], d_arr[m1], c=GRAIN1_COLOR, s=40, alpha=0.8, label=r"Grain 1 ($d \leq 0$)")
        if np.any(m2):
            ax.scatter(u_arr[m2], d_arr[m2], facecolors="none", edgecolors=GRAIN2_COLOR, s=40, linewidths=1.2, label=r"Grain 2 ($d > 0$)")
    else:
        ax.scatter(u_arr, d_arr, c="#1f77b4", s=40, alpha=0.8, edgecolors="black", linewidths=0.5)

    # Draw boundary plane line at d = 0
    if len(u_arr) > 0:
        min_u, max_u = float(np.min(u_arr)), float(np.max(u_arr))
        margin = max(0.5, (max_u - min_u) * 0.05)
        ax.plot(
            [min_u - margin, max_u + margin],
            [0.0, 0.0],
            color="#d62728",
            linestyle="--",
            linewidth=1.8,
            label="Boundary Plane ($d=0$)",
            zorder=2,
        )

    ax.set_xlabel(r"In-Plane Coordinate $u$ ($a$)", fontsize=11)
    ax.set_ylabel(r"Perpendicular Distance $d$ ($a$)", fontsize=11)
    ax.set_title(title, fontsize=12, fontweight="bold")
    ax.set_aspect("equal", adjustable="datalim")
    ax.grid(True, linestyle=":", alpha=0.5)
    ax.legend(loc="upper right", framealpha=0.9, fontsize=9)

    fig.tight_layout()
    return fig
