// Copyright (c) 2026, Paul Scherrer Institute, Villigen PSI, Switzerland
/**
 * Hard-edge elements apply their field averaged over each particle's time step
 * (AbsBeamline/HardEdgeTransit.h) instead of sampling it at the step midpoint. Tests of the transit
 * interval and of the Multipole (quadrupole) kernel. The IDEAL RF gap is tested in TestRFCavity
 * (IdealRFCavityTest.StepAveragedGainIsTheTransitIntegralForAnyTimeGrid).
 */
#include <gtest/gtest.h>
#include <algorithm>
#include <cmath>
#include <memory>
#include <vector>
#include "AbsBeamline/HardEdgeTransit.h"
#include "AbstractObjects/OpalData.h"
#include "BeamlineCore/MultipoleRep.h"
#include "PartBunch/PartBunch.h"
#include "Physics/Physics.h"
#include "Structure/Beam.h"
#include "Utilities/Options.h"

TEST(HardEdgeTransit, InsideIntervalOfTheStep) {
    const double length = 0.1, dt = 1.0, v = 0.05;  // the path covers 0.05 per step
    auto transit = hardEdgeTransit(0.05, v, dt, length);  // inside for the whole step
    EXPECT_DOUBLE_EQ(transit.tau1, -0.5);
    EXPECT_DOUBLE_EQ(transit.tau2, 0.5);
    transit = hardEdgeTransit(-0.01, v, dt, length);  // midpoint before the entrance, enters at 0.2
    EXPECT_NEAR(transit.tau1, 0.2, 1e-15);
    EXPECT_DOUBLE_EQ(transit.tau2, 0.5);
    EXPECT_NEAR(transit.duration(), 0.3, 1e-15);
    transit = hardEdgeTransit(0.105, v, dt, length);  // midpoint after the exit, left at -0.1
    EXPECT_DOUBLE_EQ(transit.tau1, -0.5);
    EXPECT_NEAR(transit.tau2, -0.1, 1e-15);
    transit = hardEdgeTransit(0.05, 0.5, dt, length);  // step longer than the element
    EXPECT_NEAR(transit.duration(), 0.2, 1e-15);
    EXPECT_NEAR(transit.centre(), 0.0, 1e-15);
    transit = hardEdgeTransit(-0.01, -v, dt, length);  // moving backwards: inside before -0.2
    EXPECT_DOUBLE_EQ(transit.tau1, -0.5);
    EXPECT_NEAR(transit.tau2, -0.2, 1e-15);
    transit = hardEdgeTransit(0.105, -v, dt, length);  // moving backwards: enters at 0.1
    EXPECT_NEAR(transit.tau1, 0.1, 1e-15);
    EXPECT_DOUBLE_EQ(transit.tau2, 0.5);
    EXPECT_TRUE(hardEdgeTransit(-0.03, v, dt, length).empty());  // reaches only -0.005
    EXPECT_TRUE(hardEdgeTransit(1.0, v, dt, length).empty());
    EXPECT_DOUBLE_EQ(hardEdgeTransit(0.0, 0.0, dt, length).duration(), 1.0);  // at rest: entrance
    EXPECT_TRUE(hardEdgeTransit(length, 0.0, dt, length).empty());           // inclusive, exit not
    EXPECT_EQ(transitSinc(0.0), 1.0);
    EXPECT_NEAR(transitSinc(1e-5), std::sin(1e-5) / 1e-5, 1e-15);  // series vs division: one rounding step
    EXPECT_NEAR(transitSinc(0.7), std::sin(0.7) / 0.7, 1e-15);
}

class HardEdgeMultipoleTest : public testing::Test {
protected:
    static void SetUpTestSuite() {
        int argc    = 0;
        char** argv = nullptr;
        ippl::initialize(argc, argv);
        OpalData::getInstance()->storeInputFn("hard_edge_test.opal");
        gmsg                = new Inform(nullptr, -1);
        Options::enableHDF5 = false;
    }
    static void TearDownTestSuite() {
        delete gmsg;
        gmsg = nullptr;
        ippl::finalize();
    }
    std::shared_ptr<PartBunch_t> makeBunch(size_t count) {
        beam       = std::make_shared<Beam>();
        auto bunch = std::make_shared<PartBunch_t>(
                std::vector{1.0}, std::vector{1.0}, std::vector<Beam*>{Beam::find("UNNAMED_BEAM")},
                std::vector<size_t>{count}, 1.0, "LF2",
                opalx::spacecharge::CartesianDomainConfig3D{.periodicParticleBoundary = true});
        bunch->getParticleContainer()->createParticles(count);
        return bunch;
    }
    std::shared_ptr<Beam> beam;
};

// Particles crossing a quadrupole with coarse steps collect the path integral of B_y = G x
// exactly, for any step length and any position relative to the time grid. Midpoint sampling gives
// a whole number of kicks per particle, i.e. an integrated gradient that varies by up to v dt / L.
TEST_F(HardEdgeMultipoleTest, IntegratedGradientDoesNotDependOnTheTimeGrid) {
    const double length = 0.15, gradient = 2.0;  // m, T/m
    MultipoleRep quad("quad");
    quad.getGeometry().setElementLength(length);
    quad.setNormalComponent(1, gradient);
    quad.setAperture(ApertureType::RECTANGULAR, {0.05, 0.05});
    const Vector_t<double, 3> p{0.3, 0., 300.};  // beta gamma, x' = 1 mrad
    const double toVelocity     = Physics::c / std::sqrt(1. + dot(p, p));
    const Vector_t<double, 3> v = toVelocity * p;
    constexpr size_t count      = 16;
    const auto bunch            = makeBunch(count);
    const auto pc               = bunch->getParticleContainer();
    quad.initialise(bunch.get());
    for (double stepsPerMagnet : {7.3, 1.0, 0.6}) {
        const double dt = length / (v[2] * stepsPerMagnet);
        std::vector<Vector_t<double, 3>> start(count);
        for (size_t k = 0; k < count; ++k)
            start[k] = Vector_t<double, 3>{1.e-3, 0., -0.02 - v[2] * dt * k / count};
        std::vector<double> integral(count, 0.), sampled(count, 0.);
        const double tEnd = (length - start[count - 1][2]) / v[2] + 2. * dt;
        auto r            = Kokkos::create_mirror_view(pc->R.getView());
        for (int n = 0; n * dt < tEnd; ++n) {
            const double tMid = (n + 0.5) * dt;
            for (size_t k = 0; k < count; ++k)
                r(k) = start[k] + tMid * v;
            Kokkos::deep_copy(pc->R.getView(), r);
            Kokkos::deep_copy(pc->P.getView(), p);
            Kokkos::deep_copy(pc->B.getView(), Vector_t<double, 3>(0));
            bunch->setT(n * dt);
            bunch->setdT(dt);
            quad.apply(pc);
            const auto b = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc->B.getView());
            for (size_t k = 0; k < count; ++k) {
                EXPECT_DOUBLE_EQ(b(k)[0], 0.);
                integral[k] += b(k)[1] * v[2] * dt;  // T m
                Vector_t<double, 3> e(0), point(0);
                quad.apply(r(k), p, tMid, e, point);
                sampled[k] += point[1] * v[2] * dt;
            }
        }
        double low = 1e300, high = -1e300;
        for (size_t k = 0; k < count; ++k) {
            // x is linear in z, so the integral is G L x(L / 2).
            const double exact =
                    gradient * length * (start[k][0] + p[0] / p[2] * (0.5 * length - start[k][2]));
            EXPECT_NEAR(integral[k], exact, 1e-12 * std::abs(exact))
                    << "steps per magnet " << stepsPerMagnet << ", particle " << k;
            low  = std::min(low, sampled[k] - exact);
            high = std::max(high, sampled[k] - exact);
        }
        // With a whole number of steps per magnet every particle gets the same number of kicks.
        if (std::abs(stepsPerMagnet - std::round(stepsPerMagnet)) > 0.1)
            EXPECT_GT(high - low, 0.5 * gradient * 1.e-3 * v[2] * dt)
                    << "steps per magnet " << stepsPerMagnet;
    }

    // A particle at rest sees the field at its position for the whole step, or nothing.
    auto r = Kokkos::create_mirror_view(pc->R.getView());
    for (size_t k = 0; k < count; ++k)
        r(k) = Vector_t<double, 3>{1.e-3, 0., k < count / 2 ? 0.5 * length : 1.5 * length};
    Kokkos::deep_copy(pc->R.getView(), r);
    Kokkos::deep_copy(pc->P.getView(), Vector_t<double, 3>(0));
    Kokkos::deep_copy(pc->B.getView(), Vector_t<double, 3>(0));
    quad.apply(pc);
    const auto b = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc->B.getView());
    for (size_t k = 0; k < count; ++k)
        EXPECT_DOUBLE_EQ(b(k)[1], k < count / 2 ? gradient * 1.e-3 : 0.);
}
