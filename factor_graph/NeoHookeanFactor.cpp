#include "NeoHookeanFactor.hpp"

NeoHookeanFactor::NeoHookeanFactor(
    const gtsam::SharedNoiseModel& noise_model,
    const std::vector<gtsam::Key>& keys,
    const Mesh* mesh
)
    : NeoHookeanFactor(noise_model, keys)
    , _mesh(mesh)
{

}

gtsam::Vector NeoHookeanFactor::unwhitenedError(
    const gtsam::Values &x,
    gtsam::OptionalMatrixVecType H=nullptr
) const override
{

}