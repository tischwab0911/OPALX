//
// Class FieldSolverCmd
//   The class for the OPAL FIELDSOLVER command.
//   Stores parsed mesh, boundary, and algorithm attributes. SpaceCharge owns
//   their conversion and solver compatibility validation.
//
// Copyright (c) 200x - 2022, Paul Scherrer Institut, Villigen PSI, Switzerland
//
// All rights reserved
//
// This file is part of OPAL.
//
// OPAL is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.
//
// You should have received a copy of the GNU General Public License
// along with OPAL. If not, see <https://www.gnu.org/licenses/>.
//
#ifndef OPAL_FieldSolver_HH
#define OPAL_FieldSolver_HH

#include <string>
#include "AbstractObjects/Definition.h"
#include "Algorithms/PartData.h"
#include "Attributes/Attributes.h"
#include "PartBunch/BCHandler.hpp"
#include "Structure/BinningCmd.h"

#include "Ippl.h"

enum class FieldSolverCmdType : short {
    NONE   = -1,
    FFT    = 0,
    OPEN   = 1,
    CG     = 2,
    P3M    = 3,
    FFT2D5 = 4,
    KV     = 5,
    BH     = 6
};

// The attributes of class FieldSolverCmd.
namespace FIELDSOLVER {
    enum {
        TYPE,           // The field solver name
        BINS,           // Name of BINNING definition or NONE
        NX,             // mesh size in x
        NY,             // mesh size in y
        NZ,             // mesh size in z
        PARFFTX,        // parallelized grid in x
        PARFFTY,        // parallelized grid in y
        PARFFTZ,        // parallelized grid in z
        BCFFTX,         // Poisson-domain boundary in x
        BCFFTY,         // Poisson-domain boundary in y
        BCFFTZ,         // Poisson-domain boundary in z
        GREENSF,        // Green function for OPEN; P3M selects its kernel internally
        P3MRCUT,        // P3M particle-particle cutoff radius [m]
        P3MRCUTCELLS,   // P3M cutoff in units of the largest mesh spacing
        REPEATS,        // shifted kernel copies on each side along z [OPEN, P3M]
        REPEATSPACING,  // lab-frame spacing of the copies in metres [OPEN, P3M]
        PERIODICBOX,    // edge length of a fixed all-periodic cube [m]; zero follows the particles
        BBOXINCR,       // how much the boundingbox is increased
        FFT2D5MODEL,    // Explicit FFT2D5 model identity; ORIGINAL is currently supported
        PIPEMODE,       // One of OPEN, CIRCULAR, PLATES, NONE [FFT2D5 only]
        BEAMR,          // Beam radius in metres [FFT2D5 only]
        CLOSEDRING,     // TRUE if the ring is closed [FFT2D5 only]
        PIPESIZEX,      // Size of the pipe in meters in the transverse direction [FFT2D5 only]
        PIPESIZEY,      // Size of the pipe in meters in the vertical direction [FFT2D5 only]
        REFPATHFNAME,   // Reference path file name [FFT2D5 only]
        SCATTERLONGITUDINALLY,  // Scatter charge between longitudinal slices [FFT2D5 only]
        CURRENT,                // Explicit coasting current magnitude [A], KV only.
        BHTHETA,                // Barnes-Hut multipole acceptance angle [BH only]
        BHSOFTENING,            // Barnes-Hut Plummer-like softening length in metres [BH only]
        BHLEAFH,                // Use the octree leaf size as per-particle softening [BH only]
        BHDIRECT,               // Direct O(N^2) summation instead of the tree [BH only]
        BHSOFTENINGREL,         // Softening in rest-frame mean particle spacings [BH only]
        BHBOXMARGIN,            // Domain box margin per side, fraction of the extent [BH only]
        BHBOXSLACK,             // Box oversize tolerated before it is refitted [BH only]
        BHSTATS,                // Per-solve interaction counts and stage timers [BH only]
        BHPRECISION,            // DOUBLE or MIXED NBody precision policy [BH only]
        BHRELATIVISTIC,         // AUTO, FRAME or PARTICLE source velocities [BH only]
        BHTHETAV,               // Rapidity acceptance of tree cells, PARTICLE only [BH only]
        BHVELOCITYMULTIPOLE,    // TAYLOR or GAUSS far field of tree cells, PARTICLE only [BH only]
        BHPERIODZ,              // Lab-frame period along z of a bunch train, 0 = open [BH only]
        BHREPLICAS,             // Periodic copies summed on each side along z [BH only]
        SIZE
    };
}

/** @brief Parsed FIELDSOLVER attributes; compatibility is validated in SpaceCharge.
 * TYPE=KV selects the transverse infinite-coasting linear RMS closure. CURRENT is
 * an explicit magnitude [A], equal to the source KV MATCH current. It is independent
 * of BCHARGE and longitudinal sample widths. Mesh/PIC/pipe/image controls are rejected.
 */
class FieldSolverCmd : public Definition {
public:
    /// Exemplar constructor.
    FieldSolverCmd();

    virtual ~FieldSolverCmd();

    /// Make clone.
    virtual FieldSolverCmd* clone(const std::string& name);

    /// Find named FieldSolverCmd.
    static FieldSolverCmd* find(const std::string& name);

    std::string getType() const;
    double getCoastingCurrent() const;
    std::string getBinsName() const;
    BinningCmd* getBinningCmd() const;
    std::string getGreensFunction() const;
    double getP3MCutoff() const;
    /// P3M cutoff in units of the largest mesh spacing (default 2 when RCUT is not given).
    double getP3MCutoffCells() const;
    double getPeriodicBox() const;
    /// Whether RCUT or RCUT_CELLS was set in the input, rather than left at its default.
    bool hasP3MCutoff() const;
    bool hasP3MCutoffCells() const;
    /// Copies of the bunch field on each side along z (REPEATS) and their spacing [m].
    int getRepeatCount() const;
    double getRepeatSpacing() const;

    /// Returns solver boundary conditions handler object.
    BCHandler<3> constructBCHandler() const;

    /// Return meshsize
    double getNX() const;

    /// Return meshsize
    double getNY() const;

    /// Return meshsize
    double getNZ() const;

    void setNX(double);

    void setNY(double);

    void setNZ(double);

    double getBoxIncr() const;

    /// Update the field solver data.
    virtual void update();

    /// Execute (init) the field solver data.
    virtual void execute();

    bool hasBinningCmd() const { return getBinningCmd() != nullptr; }

    FieldSolverCmdType getFieldSolverCmdType() const;

    ippl::Vector<bool, 3> getDomainDecomposition() const;

    Inform& printInfo(Inform& os) const;

    /// Return the configured FFT2D5 identity; ORIGINAL is the default and only supported model.
    std::string getFFT2D5Model() const;
    /// Whether FFT2D5MODEL was explicitly supplied rather than inherited from its default.
    bool hasFFT2D5Model() const;
    /** @brief Set a predefined FFT2D5 model identity.
     * @param model ORIGINAL; invalid predefined values are rejected by attribute validation. */
    void setFFT2D5Model(const std::string& model);
    std::string getPipeMode() const;
    double getBeamRadius() const;
    bool getClosedRing() const;
    bool getScatterLongitudinally() const;
    double getPipeSizeX() const;
    double getPipeSizeY() const;
    std::string getRefPathFileName() const;
    double getBHTheta() const;
    double getBHSoftening() const;
    bool getBHLeafBasedSoftening() const;
    bool getBHDirectSum() const;
    double getBHRelativeSoftening() const;
    double getBHBoxMargin() const;
    double getBHBoxSlack() const;
    bool getBHStatistics() const;
    std::string getBHPrecision() const;
    std::string getBHRelativistic() const;
    double getBHThetaV() const;
    std::string getBHVelocityMultipole() const;
    double getBHPeriodZ() const;
    double getBHReplicas() const;
    void setPipeMode(const std::string& pipeMode);
    void setBeamRadius(double beamRadius);
    void setClosedRing(bool closedRing);
    void setScatterLongitudinally(bool val);
    void setPipeSizeX(double pipeSizeX);
    void setPipeSizeY(double pipeSizeY);
    void setRefPathFileName(const std::string& refPathFileName);
    void setBHTheta(double theta);
    void setBHSoftening(double softening);
    void setBHLeafBasedSoftening(bool enabled);
    void setBHDirectSum(bool enabled);
    void setBHRelativeSoftening(double factor);
    void setBHBoxMargin(double margin);
    void setBHBoxSlack(double slack);
    void setBHStatistics(bool enabled);
    void setBHPrecision(const std::string& precision);
    void setBHRelativistic(const std::string& mode);
    void setBHThetaV(double thetaV);
    void setBHVelocityMultipole(const std::string& multipole);
    void setBHPeriodZ(double period);
    void setBHReplicas(double replicas);

private:
    // Not implemented.
    FieldSolverCmd(const FieldSolverCmd&);
    void operator=(const FieldSolverCmd&);

    // Clone constructor.
    FieldSolverCmd(const std::string& name, FieldSolverCmd* parent);
};

inline Inform& operator<<(Inform& os, const FieldSolverCmd& fs) { return fs.printInfo(os); }

#endif  // OPAL_FieldSolverCmd_HH
