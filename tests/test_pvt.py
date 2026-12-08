# SPDX-License-Identifier: GPL-3.0-or-later
"""The PVT solver on a synthetic constellation: put a receiver somewhere, invent six orbits
with a spread of geometry, compute what each channel WOULD observe (transmit time at a common
receive instant, plus SV clock offsets), and require the solver to get the receiver back.
Gate 3 proper (against numpy-gps on real air) needs a capture; this is the solver's own truth."""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "python"))
from gpsrx import pvt  # noqa: E402

FS = 2.048e6
# a plausible receiver: mid-latitude, near sea level (an arbitrary point in the North Atlantic)
RX_LLH = (45.0, -30.0, 120.0)


def llh_to_ecef(lat, lon, h):
    a, f = 6378137.0, 1 / 298.257223563
    e2 = f * (2 - f)
    la, lo = np.radians(lat), np.radians(lon)
    N = a / np.sqrt(1 - e2 * np.sin(la) ** 2)
    return np.array([(N + h) * np.cos(la) * np.cos(lo), (N + h) * np.cos(la) * np.sin(lo), (N * (1 - e2) + h) * np.sin(la)])


def constellation(t0, rx):
    """Six GPS-like orbits chosen so the satellites are ABOVE the receiver at t0: for each, pick
    an argument of latitude that puts the satellite roughly over a target direction and a node
    that lines the plane up, then keep it if it is really visible. Inventing elements blind put
    two of six above the horizon (measured); this places them on purpose."""
    base = dict(af1=0.0, af2=0.0, Crs=0.0, dn=0.0, Cuc=0.0, Cus=0.0, Cic=0.0, Cis=0.0, Crc=0.0, IDOT=0.0,
                sqrtA=5153.7, e=0.005, toe=t0, toc=t0, WN=345, i0=0.96, OmegaDot=-8e-9)
    lat, lon, _ = pvt.ecef_to_llh(rx)
    eph, rng = [], np.random.default_rng(7)
    k = 0
    while len(eph) < 6 and k < 400:
        k += 1
        # a satellite over a point within ~35 degrees of the receiver is well above its horizon
        dlat, dlon = rng.uniform(-30, 30), rng.uniform(-40, 40)
        sub_lat, sub_lon = np.radians(lat + dlat), np.radians(lon + dlon)
        # for inclination i0 the sub-satellite latitude fixes the argument of latitude u:
        # sin(sub_lat) = sin(i0) sin(u); the node then follows from the longitude
        if abs(np.sin(sub_lat)) > np.sin(base["i0"]):
            continue
        u = np.arcsin(np.sin(sub_lat) / np.sin(base["i0"]))
        if rng.random() < 0.5:
            u = np.pi - u
        # longitude of the ascending node in ECEF terms at t0: lon_sub = Om_ecef + atan2(cos i sin u, cos u)
        Om_ecef = sub_lon - np.arctan2(np.cos(base["i0"]) * np.sin(u), np.cos(u))
        Om0 = Om_ecef + pvt.OMEGA_E * t0                       # sat_ecef subtracts OMEGA_E * toe
        om = rng.uniform(0, 2 * np.pi)
        e = dict(base, prn=len(eph) + 1, Omega0=Om0, M0=u - om, omega=om, af0=rng.uniform(-3e-4, 3e-4))
        _, el = pvt.az_el(rx, pvt.sat_ecef(e, t0))
        if el > np.radians(15):
            eph.append(e)
    return eph


def visible(rx, ephs, t):
    return [e for e in ephs if pvt.az_el(rx, pvt.sat_ecef(e, t))[1] > np.radians(10)]


def observe(rx, eph, t_rx):
    """What a channel would report at receive time t_rx (GPS): the SV transmit time in the SV's
    own clock, i.e. t_tx(gps) + clock offset - found by iterating the light-time equation with
    the Earth rotating under the signal (Sagnac)."""
    t_tx = t_rx - 0.07
    for _ in range(10):
        sp = pvt.sat_ecef(eph, t_tx)
        tau = t_rx - t_tx
        th = pvt.OMEGA_E * tau
        rot = np.array([[np.cos(th), np.sin(th), 0], [-np.sin(th), np.cos(th), 0], [0, 0, 1]])
        _, el = pvt.az_el(rx, rot @ sp)
        t_tx = t_rx - (np.linalg.norm(rot @ sp - rx) + pvt.tropo_delay(el)) / pvt.C     # the air adds delay
    return t_tx + pvt.clock_corr(eph, t_tx)        # to first order the SV-clock reading at transmit


def test_solver_recovers_the_receiver_from_six_satellites():
    t0 = 302400.0
    rx = llh_to_ecef(*RX_LLH)
    ephs = constellation(t0, rx)
    assert len(ephs) == 6, len(ephs)
    t_rx = t0 + 100.0
    ephs = visible(rx, ephs, t_rx)
    assert len(ephs) >= 5, len(ephs)
    entries = [dict(prn=e["prn"], eph=e, t_sv=observe(rx, e, t_rx)) for e in ephs]
    fx = pvt.solve(entries)
    err = np.linalg.norm(np.array(fx["ecef"]) - rx)
    assert err < 0.5, (err, fx["rms_m"])
    assert fx["rms_m"] < 0.5
    assert fx["altitude_plausible"]


def test_transmit_time_from_a_channel_count_and_common_instant():
    """Two channels anchored at different periods whose epochs arrived at different samples must
    be referred to one instant: an epoch that arrived 2048 samples earlier is slid 1 ms forward."""
    anchor_a = (1000, 302400.0)
    anchor_b = (3500, 302406.0)
    obs_a = {"epochs": 1000 + 8000, "epoch_sample": 20_480_000.25, "carrier_hz": 0.0}
    obs_b = {"epochs": 3500 + 5500, "epoch_sample": 20_480_000.25 - 2048, "carrier_hz": 0.0}
    ta = pvt.transmit_time_sv(obs_a, anchor_a, FS)
    tb = pvt.transmit_time_sv(obs_b, anchor_b, FS)
    assert abs(ta - 302408.0) < 1e-9 and abs(tb - 302411.5) < 1e-9
    s_ref, out = pvt.refer_to_common_sample([dict(prn=1, eph=None, t_sv=ta, epoch_sample=obs_a["epoch_sample"]),
                                             dict(prn=2, eph=None, t_sv=tb, epoch_sample=obs_b["epoch_sample"])], FS)
    assert s_ref == obs_a["epoch_sample"]
    assert abs(out[1]["t_sv"] - (302411.5 + 1e-3)) < 1e-12


def test_observable_reports_the_epochs_fractional_arrival_sample():
    """The channel's period ends on a whole sample a little AFTER the code epoch; the observable
    must give the epoch's own arrival, fractional. A third of a chip is 100 m: this matters."""
    from gpsrx import synth
    from gpsrx.track import Channel
    x, tr = synth.satellite(9, FS, 0.3, doppler_hz=500.0, code_phase_samples=1000)
    ch = Channel(9, FS, 500.0, 1000)
    xd = x.astype(np.complex128)
    pos = 0
    for _ in range(250):
        n = ch.samples_needed()
        ch.step(xd[pos:pos + n])
        pos += n
    o = ch.observable()
    assert o["samples_in"] - 2 < o["epoch_sample"] <= o["samples_in"]
    # the synthetic code started at sample 1000 and runs at tr['code_rate']: epoch k arrives at
    # 1000 + k * 1023 / rate * fs. The tracked channel's epoch count is offset by however many
    # periods the handover cost; check the arrival against the nearest true epoch.
    true = 1000 + np.arange(0, 400) * 1023.0 / tr["code_rate"] * FS
    assert np.min(np.abs(true - o["epoch_sample"])) < 0.3, np.min(np.abs(true - o["epoch_sample"]))   # < 0.15 chip


def test_a_wrong_clock_correction_order_would_be_kilometres_off():
    """Law 1, as a number: applying af0 = 2.1e-4 s BEFORE the integer-ms assembly would move that
    satellite's pseudorange by c * af0 = 63 km. The solver applies it after; the truth generator
    applies it consistently, so a correct fix means the order is right."""
    assert abs(pvt.C * 2.1e-4 - 62956) < 1


def test_raim_names_and_excludes_the_one_bad_pseudorange():
    """Six satellites, one of them 300 m wrong: the chi-square test fails, exclusion finds the
    culprit, and the fix is back under a metre."""
    t0 = 302400.0
    rx = llh_to_ecef(*RX_LLH)
    ephs = constellation(t0, rx)
    t_rx = t0 + 100.0
    ephs = visible(rx, ephs, t_rx)
    assert len(ephs) >= 6
    entries = [dict(prn=e["prn"], eph=e, t_sv=observe(rx, e, t_rx), cn0_db=45.0) for e in ephs[:6]]
    bad = entries[2]["prn"]
    entries[2]["t_sv"] -= 300.0 / pvt.C                      # 300 m too long a range
    fx_noraim = pvt.solve(entries, raim=False)
    fx = pvt.solve(entries)
    assert not fx_noraim["raim"]["pass"] and np.linalg.norm(np.array(fx_noraim["ecef"]) - rx) > 20
    assert fx["raim"]["excluded"] == bad and fx["raim"]["pass"], fx["raim"]
    assert fx["n"] == 5 and bad not in fx["prns"]
    assert np.linalg.norm(np.array(fx["ecef"]) - rx) < 1.0, fx["rms_m"]


def test_a_detected_fault_that_cannot_be_isolated_is_not_believed():
    """Five satellites, one 300 m wrong: RAIM sees it (one degree of freedom) but cannot say
    which; the fix must come back valid=False rather than as a position."""
    t0 = 302400.0
    rx = llh_to_ecef(*RX_LLH)
    ephs = visible(rx, constellation(t0, rx), t0 + 100.0)[:5]
    entries = [dict(prn=e["prn"], eph=e, t_sv=observe(rx, e, t0 + 100.0), cn0_db=45.0) for e in ephs]
    entries[1]["t_sv"] -= 300.0 / pvt.C
    fx = pvt.solve(entries)
    assert not fx["raim"]["pass"] and fx["raim"]["excluded"] is None
    assert fx["altitude_plausible"] and not fx["valid"]


def test_the_solve_gives_gps_time_at_the_receive_sample():
    """The receiver clock bias is solved with the position: t_rx comes back as GPS time to nanoseconds."""
    t0 = 302400.0
    rx = llh_to_ecef(*RX_LLH)
    t_rx = t0 + 100.0
    ephs = visible(rx, constellation(t0, rx), t_rx)
    entries = [dict(prn=e["prn"], eph=e, t_sv=observe(rx, e, t_rx), cn0_db=45.0) for e in ephs]
    fx = pvt.solve(entries)
    assert abs(fx["t_rx"] - t_rx) < 5e-9, fx["t_rx"] - t_rx          # 5 ns = 1.5 m


def test_two_systems_solve_with_an_inter_system_bias():
    """Four GPS and three 'Galileo' satellites (the same orbit model, their own mu) whose clocks
    run 25 ns ahead: the solver carries a fifth unknown and recovers the position to < 1 m and
    the bias to a nanosecond."""
    t0 = 302400.0
    rx = llh_to_ecef(*RX_LLH)
    t_rx = t0 + 100.0
    ephs = visible(rx, constellation(t0, rx), t_rx)
    rng = np.random.default_rng(1)
    more = [dict(e, prn=e["prn"] + 20, mu=3.986004418e14, Omega0=e["Omega0"] + rng.uniform(-0.6, 0.6),
                 M0=e["M0"] + rng.uniform(-0.6, 0.6)) for e in ephs[:3]]
    more = visible(rx, more, t_rx)
    assert len(ephs) >= 4 and len(more) >= 2, (len(ephs), len(more))
    isb = 25e-9
    entries = [dict(prn=e["prn"], eph=e, t_sv=observe(rx, e, t_rx), cn0_db=45.0, sys="GPS") for e in ephs]
    entries += [dict(prn=e["prn"], eph=e, t_sv=observe(rx, e, t_rx) + isb, cn0_db=45.0, sys="GAL") for e in more]
    fx = pvt.solve(entries)
    assert np.linalg.norm(np.array(fx["ecef"]) - rx) < 1.0, fx["rms_m"]
    assert fx["isb_s"] is not None and abs(fx["isb_s"] - isb) < 1e-9, fx["isb_s"]
    assert fx["valid"]


def test_the_watchdog_sees_lost_samples_as_a_clock_jump():
    """Samples dropped by the radio (a SoapySDR overflow) are invisible to every channel - each
    goes on counting code periods - and show up in exactly one place: the sample clock's offset
    from GPS time jumps by the gap. The watchdog compares each valid fix's offset with the one
    predicted from the last fix and the fitted drift. Two solves of the synthetic constellation one
    second apart: with the stream intact the offset moves by the drift alone; with 2016 samples
    (one USB transfer) missing between them it jumps by 2016 / fs and the watchdog names the gap."""
    t0 = 302400.0
    rx = llh_to_ecef(*RX_LLH)
    ephs = constellation(t0, rx)
    fs, drift = 2.048e6, -800e-9                         # the RSPdx: -800 ppb
    fixes = []
    for k, t_rx in enumerate((t0 + 100.0, t0 + 101.0)):
        vis = visible(rx, ephs, t_rx)
        fx = pvt.solve([dict(prn=e["prn"], eph=e, t_sv=observe(rx, e, t_rx)) for e in vis])
        assert fx["valid"] and abs(fx["t_rx"] - t_rx) < 1e-7
        # the sample the epoch arrived on: the sample clock runs at (1 + drift) x fs from an offset
        s_ref = (fx["t_rx"] - t0) * fs * (1 + drift) + 12345.0
        fixes.append((s_ref / fs, s_ref / fs - fx["t_rx"], drift))
    assert pvt.samples_lost(fixes[0], fixes[1]) is None                   # intact: drift alone
    assert pvt.samples_lost(fixes[0], (fixes[1][0], fixes[1][1], None)) is None
    gap = 2016.0 / fs
    dropped = (fixes[1][0] - gap, fixes[1][1] - gap, drift)               # the same instant, 2016 samples fewer
    got = pvt.samples_lost(fixes[0], dropped)
    assert got is not None and abs(got + gap) < 1e-9, got
    assert pvt.samples_lost(fixes[0], (fixes[1][0] + 60.0, fixes[1][1] - gap, drift)) is None   # too long ago to judge
    assert pvt.samples_lost(None, dropped) is None


def test_elevation_mask_leaves_low_satellites_out_when_enough_remain():
    """mask_deg: a first solve gives the elevations; satellites below the mask are left out if four
    (five with two systems) remain. Here the constellation is arranged so that one satellite sits
    low: with a 10 degree mask it is named in `masked` and the fix still recovers the receiver."""
    t0 = 302400.0
    rx = llh_to_ecef(*RX_LLH)
    ephs = constellation(t0, rx)
    t_rx = t0 + 100.0
    vis = [e for e in ephs if pvt.az_el(rx, pvt.sat_ecef(e, t_rx))[1] > np.radians(2)]
    entries = [dict(prn=e["prn"], eph=e, t_sv=observe(rx, e, t_rx)) for e in vis]
    els = {e["prn"]: np.degrees(pvt.az_el(rx, pvt.sat_ecef(e, t_rx))[1]) for e in vis}
    low = [p for p, el in els.items() if el < 15.0]
    fx0 = pvt.solve(entries)
    fx = pvt.solve(entries, mask_deg=15.0)
    assert fx0["masked"] == []
    if low and len(entries) - len(low) >= 5:                          # five must remain: RAIM keeps a spare
        assert sorted(int(p) for p in fx["masked"]) == sorted(low), (fx["masked"], els)
        assert fx["n"] == len(entries) - len(low)
    else:
        assert fx["masked"] == [] and fx["n"] == len(entries)          # nothing to mask, or too few to spare
    assert np.linalg.norm(np.array(fx["ecef"]) - rx) < 0.5 and fx["valid"]
    # a mask that would leave fewer than four is ignored, not obeyed
    fx_all = pvt.solve(entries, mask_deg=89.0)
    assert fx_all["masked"] == [] and fx_all["n"] == len(entries)


def test_still_hold_averages_a_fixed_antenna_and_lets_go_when_it_moves():
    """StillHold: a fixed antenna's wandering fixes are held to their average; a walk and a drive are followed."""
    rng = np.random.default_rng(3)
    base = np.array([1113000.0, -4842000.0, 3985000.0])           # a point near the ellipsoid (no real site)
    la, lo, _ = pvt.ecef_to_llh(base)
    la, lo = np.radians(la), np.radians(lo)
    east = np.array([-np.sin(lo), np.cos(lo), 0.0])
    T = np.arange(0.0, 300.0, 1.0)
    wander = np.cumsum(rng.normal(0, 0.08, (len(T), 3)), axis=0)   # slow multipath-like wander, metres
    P = base + wander - wander.mean(0) + rng.normal(0, 0.6, (len(T), 3))
    f = pvt.StillHold()
    X = np.array([f.update(t, z, np.eye(3))[0][:3] for z, t in zip(P, T)])
    m = T > 60
    assert f.still
    assert np.linalg.norm((X[m] - base).std(0)) < 0.7 * np.linalg.norm((P[m] - base).std(0))
    for speed, worst in ((0.3, 5.0), (1.5, 4.0), (15.0, 20.0)):
        Pm = P.copy()
        mv = T > 150
        Pm[mv] += np.outer((T[mv] - 150) * speed, east)
        f = pvt.StillHold()
        X = np.array([f.update(t, z, np.eye(3))[0][:3] for z, t in zip(Pm, T)])
        track = np.where(T > 150, (T - 150) * speed, 0.0)
        err = np.abs((X - base) @ east - track)
        assert err[(T > 150) & (T < 200)].max() < worst, (speed, err.max())
        assert np.median(err[T > 200]) < 1.0
        assert not f.still


def test_clock_correction_takes_off_the_group_delay():
    """L1 C/A user: the broadcast clock is for the L1/L2 iono-free combination; T_GD comes off it."""
    eph = dict(toc=1000.0, af0=1e-4, af1=1e-11, af2=0.0, e=0.01, sqrtA=5153.6, M0=0.3, deltaN=4e-9, toe=1000.0)
    base = pvt.clock_corr(eph, 1500.0)
    assert abs(pvt.clock_corr(dict(eph, TGD=-1.0e-8), 1500.0) - (base + 1.0e-8)) < 1e-15


def test_iono_set_in_use_is_the_majority_and_does_not_flip_on_a_tie():
    """Satellites can carry two different ionosphere sets for a while; the one in use must not alternate."""
    a, b = ((1.0, 2.0), (3.0,)), ((1.5, 2.0), (3.0,))
    assert pvt.iono_in_use({5: a}) == a
    assert pvt.iono_in_use({5: a, 7: b}, current=a) == a          # a tie keeps the set in use
    assert pvt.iono_in_use({5: a, 7: b}, current=b) == b
    assert pvt.iono_in_use({5: a, 7: b, 9: b}, current=a) == b    # the majority wins
    use, changes = None, 0
    for prn in [5, 7, 9, 11] * 50:                                # two against two, a message from each in turn
        new = pvt.iono_in_use({5: a, 7: b, 9: a, 11: b}, current=use)
        changes += new != use
        use = new
    assert changes == 1
