"""Shared setup for the RF-Track input-conversion regression tests.

Import this module inside each worker so BDSIM and RF-Track are loaded only
in the child process.
"""

from collections.abc import Iterator
from contextlib import contextmanager
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import RF_Track as RFTrack
from bdsim import bdslinktrackerinterface


C_MM_PER_NS = 299.792458
PDG_PROTON = 2212


@contextmanager
def create_tracker() -> Iterator[bdslinktrackerinterface.BDSLinkTrackerInterface]:
    """Create a BDSIM link tracker using a temporary GMAD file."""
    # BDSLinkTrackerInterface is a singleton; use one tracker per process.
    with TemporaryDirectory(prefix="rftrack_link_") as directory:
        gmad = Path(directory) / "rftrack.gmad"
        gmad.write_text(
            'c1: rcol, l=0.1*m, xsize=0.05*m, ysize=0.05*m, material="Cu";\n'
            'l1: line=(c1);\n'
            'use, l1;\n'
            'beam, particle="proton", kineticEnergy=15*MeV;\n'
            'option, physicsList="em";\n',
            encoding="utf-8",
        )
        tracker = bdslinktrackerinterface.BDSLinkTrackerInterface.GetInstance(
            str(gmad), referenceParticlePDG=PDG_PROTON,
            referenceKineticEnergy=15.0, relativeEnergyCut=0.01, seed=1234,
        )
        tracker.GetBDSIMLink().SelectLinkElement("c1")
        yield tracker


def loaded_particles(
    tracker: bdslinktrackerinterface.BDSLinkTrackerInterface,
) -> np.ndarray:
    """Read injected protons as (external ID, x, y, Px/P, Py/P, Pz/P, T, P).

    Positions are in mm, T in ns and P in MeV/c. BDSIM's xp, yp and zp
    are direction cosines. Reconstruct P using BDSIM's own proton mass.
    """
    bunch = tracker.GetBunchLink()
    mass = tracker.GetParticlePDGMass(PDG_PROTON)
    n_particles = bunch.Size()
    data = []
    bunch.Reset()
    for _ in range(n_particles):
        particle = bunch.GetNextParticleLocal()
        momentum = np.sqrt(
            (particle.totalEnergy - mass) * (particle.totalEnergy + mass)
        )
        data.append((
            bunch.CurrentExternalParticleID(),
            particle.x, particle.y, particle.xp, particle.yp, particle.zp,
            particle.T, momentum,
        ))
    bunch.Reset()
    return np.asarray(data, dtype=float).reshape(n_particles, 8)


def make_bunch6d() -> tuple[RFTrack.Bunch6d, np.ndarray]:
    """Return a proton bunch and an independent copy of its input coordinates."""
    # x [mm], xp [mrad], y [mm], yp [mrad], t [mm/c], P [MeV/c].
    phase = np.array([
        [1.0, 2.0, -0.5, -1.0, 10.0, 168.0],
        [-2.0, -3.0, 0.8, 2.5, 0.0, 170.0],
        [0.5, 1.0, 1.2, -0.5, 5.0, 165.0],
    ])
    bunch = RFTrack.Bunch6d(float(RFTrack.protonmass), 1.0e9, 1.0, phase.copy())
    # Explicitly identify each macroparticle as a proton.
    for i in range(bunch.size()):
        bunch.get_particle(i).pdg_id = PDG_PROTON
    return bunch, phase


def make_bunch6dt(lost_downstream: bool = False) -> RFTrack.Bunch6dT:
    """Create a proton bunch containing both existing and not-yet-created particles.

    If lost_downstream is True, place the second particle further downstream
    for subsequent loss-handling tests.
    """
    # X, Px, Y, Py, Z, Pz, mass, charge, N, t0.
    # N: number of physical particles represented by each macroparticle.
    # Positions: mm; momenta: MeV/c; mass: MeV/c^2; charge: e; times: mm/c.
    phase = np.array([
        [1.0, 0.4, -0.5, -0.3, 2.0, 168.0, RFTrack.protonmass, 1., 1., 0.0],
        [-2.0, -0.7, 0.8, 0.6, -3.0, 170.0, RFTrack.protonmass, 1., 1., 5.0],
        [0.5, 0.2, 1.2, -0.1, 1.5, 165.0, RFTrack.protonmass, 1., 1., 30.0],
    ])
    if lost_downstream:
        phase[1, 4] = 50.0
    bunch = RFTrack.Bunch6dT(phase)
    # Existing particles: t0 <= bunch.t; not-yet-created particles: t0 > bunch.t.
    bunch.t = 10.0 # [mm/c]
    for i in range(bunch.size()):
        bunch.get_particle(i).pdg_id = PDG_PROTON
    return bunch
