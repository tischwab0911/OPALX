/**
 * @file SpaceChargeSolveFailure.h
 * @brief A space-charge solve that failed on every rank together, before it changed the particles.
 */

#ifndef OPALX_SPACE_CHARGE_SOLVE_FAILURE_H
#define OPALX_SPACE_CHARGE_SOLVE_FAILURE_H

#include "Utilities/OpalException.h"

#include <string>

namespace opalx::spacecharge {

    /**
     * @brief Thrown by a space-charge algorithm on all ranks at the same point when a solve cannot be
     * completed (e.g. the Barnes-Hut halo bookkeeping stayed inconsistent after a fresh domain).
     *
     * Contract: the particles (positions, momenta, time steps, IDs) are exactly as the solve received
     * them, in the reference frame; only the self-fields are invalid. The tracker can therefore write a
     * restartable checkpoint at the start of the step and stop, instead of aborting or hanging.
     */
    class SpaceChargeSolveFailure : public OpalException {
    public:
        SpaceChargeSolveFailure(const std::string& where, const std::string& what)
            : OpalException(where, what) {}
    };

}  // namespace opalx::spacecharge

#endif  // OPALX_SPACE_CHARGE_SOLVE_FAILURE_H
