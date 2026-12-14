#!/usr/bin/env python3
"""Synthetic acceptance/rejection demonstration for the TCGS bridge protocol.

The script fixes three channel maps from an independent calibration seed, generates
multi-channel data either from one rank-2 shared bridge or from independent rank-2
channel kernels, fits only one shared bridge to calibration data, and evaluates a
held-out Mahalanobis residual. A separate Monte Carlo sample calibrates the 95%
threshold under the shared-bridge model.
"""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib.pyplot as plt
import matplotlib as mpl
import numpy as np

mpl.rcParams["pdf.fonttype"] = 42
mpl.rcParams["ps.fonttype"] = 42

SEED_MAPS = 20260822
SEED_MC = 20260823
N_CHANNELS = 3
P = 6
Q = 6
N_IN = 3
N_OUT = 3
RANK = 2
N_CAL = 30
N_HOLD = 20
SIGMA = 0.03
N_THRESHOLD = 2500
N_EVAL = 2500
ALPHA = 0.05
RHO_MAX_DEMO = 0.25


def orthonormal_channel_maps(rng: np.random.Generator):
    p_in = []
    p_out = []
    for _ in range(N_CHANNELS):
        # P_in has orthonormal rows (3 x 6); P_out has orthonormal columns (6 x 3).
        q_in, _ = np.linalg.qr(rng.normal(size=(P, N_IN)))
        q_out, _ = np.linalg.qr(rng.normal(size=(Q, N_OUT)))
        p_in.append(q_in.T)
        p_out.append(q_out)
    return p_in, p_out


def rank_r_matrix(rng: np.random.Generator) -> np.ndarray:
    u = rng.normal(size=(N_OUT, RANK))
    v = rng.normal(size=(RANK, N_IN))
    k = u @ v
    # Normalize the Frobenius scale so signal-to-noise is stable across replicates.
    return k / np.linalg.norm(k, ord="fro")


def design_block(x: np.ndarray, pin: np.ndarray, pout: np.ndarray) -> np.ndarray:
    """Return linear design mapping vec(K) to vec(Y), Fortran order."""
    # y_j = Pout K Pin x_j.  vec(y_j) = ((Pin x_j)^T kron Pout) vec(K).
    blocks = []
    for j in range(x.shape[1]):
        z = pin @ x[:, j]
        blocks.append(np.kron(z.reshape(1, -1), pout))
    return np.vstack(blocks)


def simulate_dataset(
    rng: np.random.Generator,
    pin_list: list[np.ndarray],
    pout_list: list[np.ndarray],
    shared: bool,
):
    if shared:
        kernels = [rank_r_matrix(rng)] * N_CHANNELS
    else:
        kernels = [rank_r_matrix(rng) for _ in range(N_CHANNELS)]

    cal = []
    hold = []
    for chi in range(N_CHANNELS):
        for n_samples, bucket in ((N_CAL, cal), (N_HOLD, hold)):
            x = rng.normal(size=(P, n_samples))
            y_mean = pout_list[chi] @ kernels[chi] @ pin_list[chi] @ x
            y = y_mean + SIGMA * rng.normal(size=y_mean.shape)
            bucket.append((x, y, chi))
    return cal, hold


def fit_shared_kernel(cal, pin_list, pout_list) -> np.ndarray:
    design = []
    response = []
    for x, y, chi in cal:
        design.append(design_block(x, pin_list[chi], pout_list[chi]))
        response.append(y.T.reshape(-1))
    a = np.vstack(design)
    b = np.concatenate(response)
    vec_k, *_ = np.linalg.lstsq(a, b, rcond=None)
    k_ls = vec_k.reshape((N_OUT, N_IN), order="F")
    # Enforce the preregistered rank bound by truncated SVD.
    u, s, vt = np.linalg.svd(k_ls, full_matrices=False)
    s[RANK:] = 0.0
    return (u * s) @ vt


def holdout_statistic(hold, k_fit, pin_list, pout_list) -> float:
    total = 0.0
    for x, y, chi in hold:
        pred = pout_list[chi] @ k_fit @ pin_list[chi] @ x
        residual = y - pred
        total += float(np.sum((residual / SIGMA) ** 2))
    return total


def mc_stats(
    rng: np.random.Generator,
    pin_list,
    pout_list,
    shared: bool,
    n_rep: int,
) -> np.ndarray:
    values = np.empty(n_rep)
    for i in range(n_rep):
        cal, hold = simulate_dataset(rng, pin_list, pout_list, shared=shared)
        k_fit = fit_shared_kernel(cal, pin_list, pout_list)
        values[i] = holdout_statistic(hold, k_fit, pin_list, pout_list)
    return values


def main() -> None:
    root = Path(__file__).resolve().parents[1]
    figure_dir = root / "figures"
    figure_dir.mkdir(parents=True, exist_ok=True)

    map_rng = np.random.default_rng(SEED_MAPS)
    pin_list, pout_list = orthonormal_channel_maps(map_rng)

    threshold_rng = np.random.default_rng(SEED_MC)
    threshold_sample = mc_stats(
        threshold_rng, pin_list, pout_list, shared=True, n_rep=N_THRESHOLD
    )
    threshold = float(np.quantile(threshold_sample, 1.0 - ALPHA))

    eval_rng = np.random.default_rng(SEED_MC + 1)
    common_eval = mc_stats(eval_rng, pin_list, pout_list, shared=True, n_rep=N_EVAL)
    independent_eval = mc_stats(
        eval_rng, pin_list, pout_list, shared=False, n_rep=N_EVAL
    )

    empirical_size = float(np.mean(common_eval > threshold))
    empirical_power = float(np.mean(independent_eval > threshold))

    d_chan = N_CHANNELS * P * Q
    d_rank = RANK * (N_IN + N_OUT - RANK)
    rho_cap = d_rank / d_chan
    m_cal = N_CHANNELS * N_CAL * Q
    eta_fit = d_rank / m_cal
    m_hold = N_CHANNELS * N_HOLD * Q

    results = {
        "seed_maps": SEED_MAPS,
        "seed_mc": SEED_MC,
        "n_channels": N_CHANNELS,
        "p": P,
        "q": Q,
        "n_in": N_IN,
        "n_out": N_OUT,
        "rank": RANK,
        "n_calibration_inputs_per_channel": N_CAL,
        "n_holdout_inputs_per_channel": N_HOLD,
        "sigma": SIGMA,
        "d_independent": d_chan,
        "d_rank_variety_nominal": d_rank,
        "rho_cap_nominal": rho_cap,
        "rho_max_demo": RHO_MAX_DEMO,
        "m_cal_scalar": m_cal,
        "eta_fit_nominal": eta_fit,
        "m_hold_scalar": m_hold,
        "alpha": ALPHA,
        "threshold": threshold,
        "empirical_size": empirical_size,
        "empirical_power_against_independent_kernels": empirical_power,
        "common_median": float(np.median(common_eval)),
        "independent_median": float(np.median(independent_eval)),
    }
    (root / "code" / "bridge_synthetic_results.json").write_text(
        json.dumps(results, indent=2) + "\n"
    )

    # Normalize by the preregistered threshold to make the decision boundary explicit.
    common_ratio = common_eval / threshold
    independent_ratio = independent_eval / threshold

    fig, ax = plt.subplots(figsize=(7.2, 4.5))
    common_log = np.log10(common_ratio)
    independent_log = np.log10(independent_ratio)
    lo = float(min(np.quantile(common_log, 0.005), np.quantile(independent_log, 0.005)))
    hi = float(max(np.quantile(common_log, 0.995), np.quantile(independent_log, 0.995)))
    bins = np.linspace(lo, hi, 62)
    ax.hist(common_log, bins=bins, alpha=0.65, density=True, label="shared rank-2 bridge")
    ax.hist(independent_log, bins=bins, alpha=0.55, density=True, label="independent channel kernels")
    ax.axvline(0.0, linestyle="--", linewidth=1.6, label="predeclared 95% threshold")
    ax.set_xlabel(r"$\log_{10}(T/T_{0.95})$")
    ax.set_ylabel("density")
    ax.set_title("Synthetic low-rank bridge: acceptance and rejection")
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(figure_dir / "bridge_synthetic_residuals.pdf")
    fig.savefig(figure_dir / "bridge_synthetic_residuals.png", dpi=220)
    plt.close(fig)

    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()
