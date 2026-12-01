#include "NeoHookeanNodeForceFactor.hpp"

#include <gtsam/inference/Symbol.h>

NeoHookeanNodeForceFactor::NeoHookeanNodeForceFactor(
    const gtsam::SharedNoiseModel& noise_model,
    const std::vector<gtsam::Key>& keys,
    const unsigned n_idx,
    const Mesh* mesh,
    const Vec2r& external_force
)
    : NoiseModelFactor(noise_model, keys)
    , _n_idx(n_idx)
    , _mesh(mesh)
    , _external_force(external_force)
{
    // build key -> key index map
    for (unsigned i = 0; i < keys.size(); i++)
    {
        _key_to_index.insert({keys[i], i});
    }
}

gtsam::Vector NeoHookeanNodeForceFactor::unwhitenedError(
    const gtsam::Values &x,
    gtsam::OptionalMatrixVecType H
) const
{
    ForceAndJacobians fj = _mesh->nodeInternalForceAndJacobians(_n_idx, x);
    gtsam::Vector2 residual = fj.force - _external_force;
    std::cout << "Residual: " << residual.transpose() << std::endl;

    // if (H)
    // {
    //     H->resize(keys().size(), Mat2r::Zero());
    //     for (const auto& jac : fj.jacobians)
    //     {
    //         unsigned key_idx = _key_to_index.at(jac.v2);
    //         (*H)[key_idx] += jac.J;
    //     } 
    // }
    if (H)
    {
        std::vector<Mat2r> H2(keys().size(), Mat2r::Zero());
        for (const auto& jac : fj.jacobians)
        {
            unsigned key_idx = _key_to_index.at(jac.v2);
            H2[key_idx] += jac.J;
        }

        H->resize(keys().size());
        for (unsigned i = 0; i < H2.size(); i++)
        {
            (*H)[i] = H2[i];
        }

    }


    return residual;
}