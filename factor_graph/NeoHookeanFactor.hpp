#pragma once

#include <gtsam/nonlinear/NoiseModelFactorN.h>

#include "mesh.hpp"

class NeoHookeanFactor : public gtsam::NoiseModelFactor
{
private:
    /** Store a pointer to the underlying mesh.
     * The mesh will perform the necessary computations.
     */
    const Mesh* _mesh;

public:
    NeoHookeanFactor(
        const gtsam::SharedNoiseModel& noise_model,
        const std::vector<gtsam::Key>& keys,
        const Mesh* mesh
    );

    virtual gtsam::Vector unwhitenedError(
        const gtsam::Values &x,
        gtsam::OptionalMatrixVecType H=nullptr
    ) const override;
};