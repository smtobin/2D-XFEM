#include "NeoHookeanNodeForceFactor.hpp"

NeoHookeanNodeForceFactor::NeoHookeanNodeForceFactor(
    const gtsam::SharedNoiseModel& noise_model,
    const std::vector<gtsam::Key>& keys,
    const unsigned n_idx,
    const Mesh* mesh
)
    : NoiseModelFactor(noise_model, keys)
    , _n_idx(n_idx)
    , _mesh(mesh)
{

}

gtsam::Vector NeoHookeanNodeForceFactor::unwhitenedError(
    const gtsam::Values &x,
    gtsam::OptionalMatrixVecType H=nullptr
) const override
{
    ForceAndJacobians fj = _mesh->nodeInternalForceAndJacobians(_n_idx, x);

    /** TODO: (11/30/26) Assemble H from returned Jacobians.
     * Build map from key -> index in the keys vector for this factor
     * Then use this map to put the Jacobian blocks where they should go.
     */
}