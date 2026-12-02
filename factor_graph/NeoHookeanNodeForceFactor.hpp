#pragma once

#include <gtsam/nonlinear/NonlinearFactor.h>

#include "mesh.hpp"

#include <unordered_map>

class NeoHookeanNodeForceFactor : public gtsam::NoiseModelFactor
{
private:
    /** The node in the mesh that this internal force is for */
    unsigned _n_idx;

    /** Store a pointer to the underlying mesh.
     * The mesh will perform the necessary computations.
     */
    const Mesh* _mesh;

    /** A key -> key index map. Useful for putting the Jacobian blocks in the right place. */
    std::unordered_map<gtsam::Key, unsigned> _key_to_index;

    /** Applied external force */
    Vec2r _external_force;

public:
    NeoHookeanNodeForceFactor(
        const gtsam::SharedNoiseModel& noise_model,
        const std::vector<gtsam::Key>& keys,
        unsigned n_idx,
        const Mesh* mesh,
        const Vec2r& external_force
    );

    virtual gtsam::Vector unwhitenedError(
        const gtsam::Values &x,
        gtsam::OptionalMatrixVecType H=nullptr
    ) const override;

    void setExternalForce(const Vec2r& f) { _external_force = f; }
};