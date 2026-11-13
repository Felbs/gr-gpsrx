# SPDX-License-Identifier: GPL-3.0-or-later
"""Acquisition on a synthetic sky: every satellite that is there is found at its code phase and
Doppler, nothing that is not there is reported."""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "python"))
from gpsrx import acquire, synth  # noqa: E402

FS = 2.048e6


def test_finds_every_synthetic_satellite_and_no_other():
    birds = [dict(prn=3, doppler_hz=1234.0, code_phase_samples=700, cn0_dbhz=45),
             dict(prn=7, doppler_hz=-2510.0, code_phase_samples=1500, cn0_dbhz=42),
             dict(prn=12, doppler_hz=90.0, code_phase_samples=10, cn0_dbhz=40),
             dict(prn=25, doppler_hz=4020.0, code_phase_samples=2000, cn0_dbhz=38)]
    x, _ = synth.sky(FS, 0.2, birds)
    x = x.astype(np.complex128)
    found = acquire.sky(x, FS, threshold=2.5, n_noncoh=40)
    got = {r["prn"]: r for r in found}
    assert set(got) == {b["prn"] for b in birds}, sorted(got)
    for b in birds:
        r = got[b["prn"]]
        assert abs(r["code_phase"] - b["code_phase_samples"]) < 1.0, (b, r)
        assert abs(r["doppler_hz"] - b["doppler_hz"]) < 15.0, (b, r)          # refined to ~10 Hz
    # the metric separates: every real bird well above every absent PRN
    allm = acquire.search(x, FS, n_noncoh=40)
    absent = max(v["metric"] for p, v in allm.items() if p not in got)
    present = min(v["metric"] for p, v in allm.items() if p in got)
    assert present > 1.5 * absent, (present, absent)


def test_a_30_ppm_crystal_is_found_and_the_sky_with_it():
    """An RTL-SDR-class LO: every satellite 33 kHz off. The wide pass finds the offset; the normal
    search centred on it finds them all."""
    off = 33000.0
    birds = [dict(prn=3, doppler_hz=1234.0 + off, code_phase_samples=700, cn0_dbhz=45),
             dict(prn=7, doppler_hz=-2510.0 + off, code_phase_samples=1500, cn0_dbhz=42),
             dict(prn=12, doppler_hz=90.0 + off, code_phase_samples=10, cn0_dbhz=40),
             dict(prn=25, doppler_hz=4020.0 + off, code_phase_samples=2000, cn0_dbhz=38)]
    x, _ = synth.sky(FS, 0.2, birds)
    x = x.astype(np.complex128)
    assert not acquire.sky(x, FS, threshold=2.5, n_noncoh=40)                       # +-7 kHz: nothing there
    est, n = acquire.lo_offset(x, FS, span_hz=50000.0)
    assert n >= 2 and abs(est - off) < 5000.0, (est, n)
    got = {r["prn"]: r for r in acquire.sky(x, FS, threshold=2.5, n_noncoh=40, centre_hz=est, doppler_max=10000.0)}
    assert set(got) == {3, 7, 12, 25}, sorted(got)
    for b in birds:
        assert abs(got[b["prn"]]["doppler_hz"] - b["doppler_hz"]) < 15.0


def test_a_coherent_search_finds_a_weak_satellite_the_1ms_search_leaves():
    """One strong satellite and one at 35 dB-Hz. With 4 ms added coherently before the power is
    taken, the weak one clears a threshold of 1.5 and no absent PRN does; its metric is higher
    than the 1 ms search gives it on the same samples."""
    birds = [dict(prn=5, doppler_hz=-1830.0, code_phase_samples=400, cn0_dbhz=48),
             dict(prn=19, doppler_hz=3170.0, code_phase_samples=1300, cn0_dbhz=35)]
    x, _ = synth.sky(FS, 0.2, birds)
    x = x.astype(np.complex128)
    m1 = acquire.search(x, FS, n_noncoh=100)
    m4 = acquire.search(x, FS, n_noncoh=100, coh=4)
    assert m4[19]["metric"] > 1.2 * m1[19]["metric"], (m4[19]["metric"], m1[19]["metric"])
    assert abs(m4[19]["code_phase"] - 1300) < 1.0 and abs(m4[19]["doppler_hz"] - 3170.0) <= 62.5, m4[19]
    assert max(v["metric"] for p, v in m4.items() if p not in (5, 19)) < 1.4
    got = {r["prn"]: r for r in acquire.sky(x, FS, threshold=1.5, n_noncoh=100, coh_ms=4)}
    assert set(got) == {5, 19}, sorted(got)
    assert abs(got[19]["doppler_hz"] - 3170.0) < 25.0, got[19]
