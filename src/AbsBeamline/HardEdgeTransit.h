// Copyright (c) 2026, Paul Scherrer Institute, Villigen PSI, Switzerland
#ifndef OPALX_HARD_EDGE_TRANSIT_H
#define OPALX_HARD_EDGE_TRANSIT_H

#include <Kokkos_Core.hpp>

/**
 * @brief The part of one time step that a particle spends inside a hard-edge support 0 <= z < L.
 *
 * ParallelTracker evaluates the external fields once per step, at the midpoint position of the
 * drift-kick-drift step, and the kick applies them for the whole dt. A field that switches on and
 * off at the element edges is then sampled, not integrated: depending on where its midpoints fall,
 * a particle collects floor(L / (v dt)) or one more full kick, so the integrated strength differs
 * between particles of one bunch by up to v dt / L. For the 1 cm IDEAL RF gaps of the SwissFEL
 * lattice this is ~1 MeV per gap at dt = 10 ps and still ~10 keV at 0.0625 ps.
 *
 * Elements with a hard-edge support apply instead the average of their field over the step along
 * the straight path x(tau) = x_mid + v tau, -dt/2 <= tau <= dt/2, which is exact for a field that is
 * uniform in z inside the support (and linear in x, y for the transverse part) and reduces to the
 * midpoint value when the whole step lies inside. The legacy Corrector does the same for its two
 * edges when the midpoint is inside; this also covers steps whose midpoint is outside the support
 * and steps longer than the element.
 *
 * Positions and lengths in m, velocity in m/s, times in s; tau is relative to the midpoint time.
 */
struct HardEdgeTransit {
    double tau1;  ///< entry into the support, >= -dt/2
    double tau2;  ///< exit from the support, <= dt/2

    /// True when the step does not touch the support.
    KOKKOS_INLINE_FUNCTION bool empty() const { return !(tau2 > tau1); }

    /// Time inside the support during the step.
    KOKKOS_INLINE_FUNCTION double duration() const { return empty() ? 0.0 : tau2 - tau1; }

    /// Middle of the time inside the support, relative to the midpoint time.
    KOKKOS_INLINE_FUNCTION double centre() const { return 0.5 * (tau1 + tau2); }
};

/**
 * @brief Sub-interval of the step [-dt/2, dt/2] during which 0 <= zMid + vz tau < length.
 *
 * zMid is the local longitudinal position at the field evaluation (step midpoint), vz the local
 * longitudinal velocity. A particle at rest is inside for the whole step or not at all, judged at
 * zMid with the usual entrance-inclusive, exit-exclusive convention.
 */
KOKKOS_INLINE_FUNCTION HardEdgeTransit hardEdgeTransit(
        double zMid, double vz, double dt, double length) {
    double tau1 = -0.5 * dt;
    double tau2 = 0.5 * dt;
    if (vz > 0.0) {
        tau1 = Kokkos::fmax(tau1, -zMid / vz);
        tau2 = Kokkos::fmin(tau2, (length - zMid) / vz);
    } else if (vz < 0.0) {
        tau1 = Kokkos::fmax(tau1, (length - zMid) / vz);
        tau2 = Kokkos::fmin(tau2, -zMid / vz);
    } else if (!(zMid >= 0.0 && zMid < length)) {
        tau2 = tau1;
    }
    return {tau1, tau2};
}

/// sin(x) / x, accurate near 0.
KOKKOS_INLINE_FUNCTION double transitSinc(double x) {
    return Kokkos::fabs(x) < 1e-4 ? 1.0 - x * x / 6.0 : Kokkos::sin(x) / x;
}

#endif
