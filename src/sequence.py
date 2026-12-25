"""Spin-echo sequence built from the Bloch operators (SI units)."""
import json
from pathlib import Path

import numpy as np

from src.bloch import apply_rf, grad_lobe, relax, rotate
from src.metrics import fwhm, slice_metrics
from src.pulses import sinc_pulse, g90

K = 4                                   # crusher sub-isochromats per position
Z_GRID = np.arange(-400, 401) * 0.05e-3  # default positions: +-20 mm, dz = 0.05 mm
Z_MULTI = np.arange(-1500, 1501) * 0.05e-3  # multislice grid: +-75 mm, dz = 0.05 mm
G_MIN, G_MAX, G_STEP = 0.30, 1.00, 0.025  # 180 gradient scale scan for optimise_g180
FRAC = 0.95                             # echo FWHM must stay >= FRAC * f90
G180_PATH = Path(__file__).resolve().parent.parent / "results" / "g180.json"
G180_RULE = "largest g in the scan whose echo FWHM (voxel-averaged |Mxy|) >= frac * f90 (FWHM after 90 + rephase)"


# Crushers: equal gradient lobes on both sides of the 180 dephase each voxel over
# a full cycle. We model the intra-voxel spread with K copies of each position,
# with copy j rotated by 2*pi*j/K at each crusher.
# - Spin-echo path: the 180 conjugates the first crusher's phase and the second
#   adds it back, so the net is 0 and the path survives.
# - FID made by the 180 itself (Mz tipped into the transverse plane): it gets only
#   the second phase, so it averages to zero over the K copies.

def tile_grid(z, K):
    """Positions for K copies: zt = [z, z, ..., z] (copy j fills block j)."""
    return np.tile(np.asarray(z, float), K)


def crush(M, nz, K):
    """Rotate copy j about z by 2*pi*j/K."""
    return rotate(M, 0.0, 0.0, np.repeat(2 * np.pi * np.arange(K) / K, nz), 1.0)


def voxel_avg(M, K):
    """Average over the K copies (what one voxel contributes): 3 x Nz."""
    return M.reshape(3, K, -1).mean(axis=1)


def skip_rf(M, zt, G, Tp, P):
    """A pulse that is not played: its slice-select gradient (area G*Tp) and its
    duration (relaxation) remain. Same as apply_rf with a 0 deg flip, without the steps
    (z-rotations and relaxation commute, so the order does not matter)."""
    return relax(grad_lobe(M, zt, G * Tp), Tp, P)


def excite(M, zt, n, zk, P, rephase_frac=0.5, b1_scale=1.0, play=True, window="none"):
    """90 deg about y (phase 90) with G90, then the rephasing lobe.
    b1_scale: transmit-field error; the actual flip is b1_scale * 90 deg
    (scalar, or one value per isochromat).
    play=False: no RF (skip_rf), the gradients and the time remain.
    window: RF envelope window, see pulses.sinc_pulse."""
    shape, G = sinc_pulse(n, P['tau'], P['dt'], window), g90(P)
    Tp = 2 * n * P['tau']
    if play:
        M = apply_rf(M, zt, shape, 90, 90, G, zk, P, b1_scale=b1_scale)
    else:
        M = skip_rf(M, zt, G, Tp, P)
    return grad_lobe(M, zt, -rephase_frac * G * Tp)


def spin_echo(M, zt, n, zk, g, P, K=K, rephase_frac=0.5, b1_scale=1.0,
              play_90=True, play_180=True, window="none"):
    """One TR of a spin echo. Times are measured from the centre of the 90:
      90 (-Tp/2..Tp/2) | rephase | relax to the 180 start | crush |
      180 about x with g*G90 (TE/2 +- Tp/2) | crush | relax to TE -> echo |
      relax until the next 90 would start (TRmin - Tp/2).
    The 180's own gradient is symmetric about its centre, so it refocuses itself.
    g < 1 widens the 180 slice (thickness is proportional to 1/gradient).
    b1_scale: transmit-field (B1+) error. B1 scales every pulse's amplitude, so both
    flip angles scale with it: 90 -> b1_scale*90, 180 -> b1_scale*180 (scalar or array).
    play_90, play_180: False skips that pulse's RF (its gradient lobes and its time,
    with relaxation, remain); used to split the crosstalk into 90 and 180 parts.
    window: RF envelope window of both pulses, see pulses.sinc_pulse."""
    Tp = 2 * n * P['tau']
    assert P['TE'] / 2 - Tp >= 0, "pulses overlap: TE/2 < Tp"
    assert P['TRmin'] - P['TE'] - Tp / 2 >= 0, "TRmin too short"
    nz = M.shape[1] // K
    shape, G = sinc_pulse(n, P['tau'], P['dt'], window), g90(P)
    M = excite(M, zt, n, zk, P, rephase_frac, b1_scale, play_90, window)
    M = relax(M, P['TE'] / 2 - Tp, P)
    M = crush(M, nz, K)
    if play_180:
        M = apply_rf(M, zt, shape, 180, 0, g * G, zk, P, b1_scale=b1_scale)
    else:
        M = skip_rf(M, zt, g * G, Tp, P)
    M = crush(M, nz, K)
    M = relax(M, P['TE'] / 2 - Tp / 2, P)
    M_echo = M.copy()
    M_end = relax(M, P['TRmin'] - P['TE'] - Tp / 2, P)
    return M_echo, M_end


def equilibrium(N, P):
    M = np.zeros((3, N)); M[2] = P['M0']
    return M


def optimise_g180(n, P, frac=FRAC, z=Z_GRID, K=K, refine=None, cache=None, window="none"):
    """Choose the 180 gradient scale g. At g = 1 the refocusing profile is narrower
    than the 90's excitation profile, so the echo slice is too thin. Scan
    g = 0.30..1.00 (step G_STEP) and return the largest g whose echo FWHM is still
    >= frac * f90.
    refine: optional finer step (e.g. 0.005); the interval above the coarse result is
      then scanned with it, and the largest g that still passes is returned.
    cache: optional dict {g: echo FWHM} shared between calls (e.g. a scan over frac).
    Returns (g_opt, gs, echo_fwhms, f90) with gs/echo_fwhms the coarse scan."""
    zt = tile_grid(z, K)
    cache = {} if cache is None else cache
    Mx = voxel_avg(excite(equilibrium(zt.size, P), zt, n, 0.0, P, window=window), K)
    f90 = fwhm(z, np.hypot(Mx[0], Mx[1]))

    def echo_fwhm(g):
        g = round(float(g), 4)
        if g not in cache:
            Me = voxel_avg(spin_echo(equilibrium(zt.size, P), zt, n, 0.0, g, P, K, window=window)[0], K)
            cache[g] = fwhm(z, np.hypot(Me[0], Me[1]))
        return cache[g]

    gs = np.round(np.arange(G_MIN, G_MAX + 1e-9, G_STEP), 3)
    fws = np.array([echo_fwhm(g) for g in gs])
    ok = fws >= frac * f90
    g_opt = gs[ok].max() if ok.any() else np.nan
    if refine and ok.any():
        for g in np.round(np.arange(g_opt + refine, g_opt + G_STEP - 1e-9, refine), 4):
            if echo_fwhm(g) >= frac * f90:
                g_opt = float(g)
            else:
                break
    return float(g_opt), gs, fws, f90


# ---------------------------------------------------------------- g180 cache
# g_opt depends only on the pulse and the scan settings, not on the tissue
# (T1, T2, M0). Entries are keyed by those pulse settings, so a cached g stays
# valid when tissue parameters change, and different pulses can sit side by side.

def g180_settings(n, P, window="none", rephase_frac=0.5, frac=FRAC, z=Z_GRID, K=K):
    """Everything that determines g_opt for sinc order n (tissue parameters excluded)."""
    return dict(n=n, tau=P['tau'], thk=P['thk'], dt=P['dt'], window=window,
                rephase_frac=rephase_frac, rule=G180_RULE, frac=frac,
                g_min=G_MIN, g_max=G_MAX, g_step=G_STEP,
                grid=dict(z_min_m=float(z[0]), z_max_m=float(z[-1]),
                          dz_m=round(float(z[1] - z[0]), 12), nz=int(z.size)), K=K)


def g180_key(st):
    g = st['grid']
    return (f"n{st['n']}_tau{st['tau']}_thk{st['thk']}_dt{st['dt']}_win-{st['window']}"
            f"_reph{st['rephase_frac']}_frac{st['frac']}_g{st['g_min']}:{st['g_max']}:{st['g_step']}"
            f"_z{g['z_min_m']}:{g['z_max_m']}:{g['dz_m']}_K{st['K']}")


def read_g180(path=G180_PATH):
    """Cached g180 results as a dict ({} if the file does not exist)."""
    path = Path(path)
    return json.loads(path.read_text()) if path.exists() else {}


def write_g180(data, path=G180_PATH):
    path = Path(path)
    path.parent.mkdir(exist_ok=True)
    path.write_text(json.dumps(data, indent=2))


def load_g180_entry(n, P, path=G180_PATH, **kw):
    """Cache entry {settings, g_opt, f90_mm, scan} for these pulse settings, or raise."""
    st = json.loads(json.dumps(g180_settings(n, P, **kw)))
    e = read_g180(path).get("entries", {}).get(g180_key(st))
    if e is None or e["settings"] != st:
        raise KeyError(f"no g180 entry for {g180_key(st)} in {path}: run "
                       "python -m experiments.stage4_single_slice --rescan")
    return e


def load_g_opt(n, P, path=G180_PATH, **kw):
    """g_opt for sinc order n from the cache (pulse settings must match)."""
    return load_g180_entry(n, P, path, **kw)["g_opt"]


def save_g180_entry(n, P, g_opt, gs, fws, f90, path=G180_PATH, **kw):
    """Store one optimisation result; other entries are kept."""
    st = g180_settings(n, P, **kw)
    d = read_g180(path)
    d.setdefault("entries", {})[g180_key(st)] = dict(
        settings=st, g_opt=float(g_opt), f90_mm=round(float(f90) * 1e3, 6),
        scan=dict(g=[float(g) for g in gs], echo_fwhm_mm=[round(float(f) * 1e3, 6) for f in fws]))
    write_g180(d, path)


# ---------------------------------------------------------------- multislice
def stack_columns(columns, z, K, P):
    """Per-isochromat arrays for independent columns simulated in one call.
    columns: list of dicts with T1, T2 (s) and optionally b1_scale (default 1).
    Layout along the isochromat axis: K crusher copies, each holding every column's full
    z-grid (copy > column > z). Crusher copy j is then still block j, as for one column,
    so crush and voxel_avg work unchanged. Returns (zt, P with T1 and T2, b1_scale); a quantity
    that is equal in all columns stays a scalar."""
    def per_iso(values):
        if len(set(values)) == 1:       # same everywhere: a scalar is enough, and faster
            return float(values[0])
        return np.tile(np.repeat(np.asarray(values, float), len(z)), K)
    zt = tile_grid(np.tile(z, len(columns)), K)
    Pc = dict(P, T1=per_iso([c["T1"] for c in columns]), T2=per_iso([c["T2"] for c in columns]))
    return zt, Pc, per_iso([c.get("b1_scale", 1.0) for c in columns])


def slice_centres(NS, gap, thk):
    """Slice centres (m), slice 1 at +z. Centre spacing = thk*(1 + gap); gap is the
    fraction of thk left empty between neighbouring slices."""
    return {k: ((NS + 1) / 2 - k) * thk * (1 + gap) for k in range(1, NS + 1)}


def order(NS, mode):
    """Acquisition order: 'sequential' = 1..NS; 'interleaved' = odd slices, then even."""
    if mode == "sequential":
        return list(range(1, NS + 1))
    if mode == "interleaved":
        return list(range(1, NS + 1, 2)) + list(range(2, NS + 1, 2))
    raise ValueError(mode)


def run_multislice(NS, gap, n, mode, g, P, K=K, spoil=True, n_TR=1,
                   reset_each_slice=False, snapshot_before=False, z=Z_MULTI,
                   rephase_frac=0.5, region="nominal", b1_scale=1.0,
                   neighbour_mode="full", target=None, window="none",
                   columns=None):
    """Multislice spin echo: one magnetisation state M for the whole object, so every
    slice's 90 and 180 also act on the neighbouring slices (their sidelobes and the
    180's wide refocusing band). That partially saturates or inverts the neighbours'
    Mz, which then has only TRmin per slot to recover: this is the crosstalk.
    Slot = one spin_echo of duration TRmin. After all NS slots, M relaxes until TR.
    spoil: zero the leftover transverse M after each slot (ideal spoiler).
    reset_each_slice: put M back to equilibrium after each slot (test switch: no crosstalk).
    K = 1: no crushers. rephase_frac: area of the 90's rephasing lobe (x G90*Tp).
    region: which positions count as the slice in the metrics (metrics.region_mask).
    b1_scale: multiplies the flip angle of every RF pulse (90 and 180, all slices).
    neighbour_mode: 'full' (default) | '90only' | '180only'. With '90only' every slice
    except `target` plays only its 90 (no 180 RF); with '180only' only its 180. The
    target slice always plays its full sequence. Splits the crosstalk on the target
    into the part caused by the neighbours' 90s and the part caused by their 180s.
    window: RF envelope window of every pulse, see pulses.sinc_pulse.
    columns: None (default: one column with P's tissue and b1_scale), or a list of dicts
    {tissue, T1, T2, b1_scale}: independent columns side by side (a phantom), all seeing
    the same pulses. T1, T2 and b1_scale then come from the columns, not from P / b1_scale.
    Returns dict: per_tr = [{k: (S, D)} for each TR]; for the last TR: mz_before
    {k: voxel-averaged Mz before slice k} (if snapshot_before), profiles
    {k: echo |Mxy(z)|} and echoes {k: voxel-averaged echo M (3 x Nz)}; z; centres;
    M = the final state.
    With columns: dict(columns, z, centres, M), where columns[c] = the column's own dict
    (tissue, T1, ...) plus its per_tr, mz_before, profiles and echoes in the format above."""
    if columns is None:
        ncol, zt = 1, tile_grid(z, K)
    else:
        assert len(columns) > 0, "columns is empty"
        assert np.ndim(b1_scale) == 0 and b1_scale == 1.0, "set b1_scale in each column"
        ncol = len(columns)
        zt, P, b1_scale = stack_columns(columns, z, K, P)
    centres = slice_centres(NS, gap, P['thk'])
    t_rest = P['TR'] - NS * P['TRmin']
    assert t_rest >= -1e-12, "NS * TRmin exceeds TR"
    assert neighbour_mode in ("full", "90only", "180only")
    assert neighbour_mode == "full" or target in centres, "neighbour_mode needs a target slice"
    M = equilibrium(zt.size, P)
    out = [dict(per_tr=[], mz_before={}, profiles={}, echoes={}) for _ in range(ncol)]

    def split(M):
        """Voxel-averaged M of each column: list of 3 x Nz."""
        A = voxel_avg(M, K).reshape(3, ncol, -1)
        return [A[:, c] for c in range(ncol)]

    for tr in range(n_TR):
        last = tr == n_TR - 1
        for o in out:
            o["per_tr"].append({})
        for k in order(NS, mode):
            if snapshot_before and last:
                for o, Mv in zip(out, split(M)):
                    o["mz_before"][k] = Mv[2].copy()
            full = neighbour_mode == "full" or k == target
            M_echo, M = spin_echo(M, zt, n, centres[k], g, P, K, rephase_frac, b1_scale,
                                  play_90=full or neighbour_mode == "90only",
                                  play_180=full or neighbour_mode == "180only",
                                  window=window)
            for o, Me in zip(out, split(M_echo)):
                o["per_tr"][-1][k] = slice_metrics(Me, z, centres[k], P['thk'], region)
                if last:
                    o["profiles"][k] = np.hypot(Me[0], Me[1])
                    o["echoes"][k] = Me
            if spoil:
                M[0:2] = 0.0
            if reset_each_slice:
                M = equilibrium(zt.size, P)
        M = relax(M, max(t_rest, 0.0), P)
    if columns is None:
        return dict(**out[0], z=z, centres=centres, M=M)
    return dict(columns=[dict(col, **o) for col, o in zip(columns, out)], z=z, centres=centres, M=M)
