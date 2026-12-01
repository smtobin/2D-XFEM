#include <gtsam/nonlinear/factorTesting.h>
#include <gtsam/inference/Symbol.h>
#include <gtsam/nonlinear/NonlinearFactor.h>

#include "mesh.hpp"
#include "NeoHookeanNodeForceFactor.hpp"

void checkJacobians(
    const gtsam::NoiseModelFactor& factor,
    const gtsam::Values& values)
{
    gtsam::Vector residual = factor.unwhitenedError(values);

    std::vector<gtsam::Matrix> H;
    factor.unwhitenedError(values, H);

    const double eps = 1e-6;

    for (size_t k = 0; k < factor.keys().size(); ++k)
    {
        gtsam::Key key = factor.keys()[k];
        gtsam::Symbol sym(key);

        gtsam::Values valuesPlus = values;
        gtsam::Values valuesMinus = values;

        gtsam::Vector2 u = values.at<gtsam::Vector2>(key);

        for (int d = 0; d < 2; ++d)
        {
            gtsam::Vector2 up = u;
            gtsam::Vector2 um = u;

            up(d) += eps;
            um(d) -= eps;

            valuesPlus.update(key, up);
            valuesMinus.update(key, um);

            gtsam::Vector rp = factor.unwhitenedError(valuesPlus);
            gtsam::Vector rm = factor.unwhitenedError(valuesMinus);

            gtsam::Vector numericalColumn = (rp - rm) / (2.0 * eps);

            gtsam::Vector analyticalColumn = H[k].col(d);

            Real err = (numericalColumn - analyticalColumn).norm();

            if (err > 1e-6)
            {
                std::cout
                    << "Key index " << k
                    << ", Key " << sym.chr() << ", " << sym.index()
                    << ", DOF " << d
                    << ", numerical: " << numericalColumn.transpose()
                    << ", analytical: " << analyticalColumn.transpose()
                    << ", error: "
                    << (numericalColumn - analyticalColumn).norm()
                << std::endl;
            }

            
        }

        valuesPlus.update(key, u);
        valuesMinus.update(key, u);
    }
}

int main()
{
    // arbitrary material parameters
    Real E = 100;
    Real nu = 0.4;
    Real lambda = E*nu / ( (1+nu)*(1-2*nu) );
    Real mu = E / (2*(1+nu));

    unsigned elems_per_side = 2;
    Mesh mesh(1, elems_per_side, lambda, mu);

    const std::vector<Vec2r>& nodes = mesh.initialNodes();
    const std::vector<std::vector<unsigned>>& adjacent_nodes = mesh.adjacentNodes();

    gtsam::Values values;

    // add values for cut parameters
    gtsam::Key cut_key1 = gtsam::Symbol('c', 0);
    gtsam::Key cut_key2 = gtsam::Symbol('c', 1);
    values.insert(cut_key1, Vec2r(-2, 0.75));
    values.insert(cut_key2, Vec2r(2, 0.75));

    // add initial values
    for (unsigned i = 0; i < nodes.size(); i++)
    {
        gtsam::Key key = gtsam::Symbol('n', i);
        values.insert(key, nodes[i] + Vec2r::Random());
    }

    auto model = gtsam::noiseModel::Diagonal::Sigmas(Vec2r(0.01, 0.01));
    for (unsigned i = 0; i < nodes.size(); i++)
    {
        std::vector<gtsam::Key> keys;
        for (unsigned j = 0; j < adjacent_nodes[i].size(); j++)
        {
            keys.push_back(gtsam::Symbol('n', adjacent_nodes[i][j]));
        }

        keys.push_back(gtsam::Symbol('c', 0));
        keys.push_back(gtsam::Symbol('c', 1));

        std::cout << "\n\n=== Node " << i << " ===" << std::endl;
        NeoHookeanNodeForceFactor factor(model, keys, i, &mesh, Vec2r::Zero());
        checkJacobians(factor, values);
    }

    // finite difference the area gradients
    std::cout << "\nFinite difference check on area gradients" << std::endl;
    unsigned e_idx = 6;
    std::vector<ElementFragmentAndAreaGradients> frags_w_grads = mesh._elementFragmentWithNode(0, e_idx, values);
    Vec2r cut_p1 = values.at<Vec2r>(cut_key1);
    gtsam::Values valuesPlus = values;
    gtsam::Values valuesMinus = values;
    const Real eps = 1e-6; 
    for (int d = 0; d < 2; d++)
    {
        Vec2r cut_p1p = cut_p1;
        Vec2r cut_p1m = cut_p1;
        cut_p1p(d) += eps;
        cut_p1m(d) -= eps;

        valuesPlus.update(cut_key1, cut_p1p);
        valuesMinus.update(cut_key1, cut_p1m);

        std::vector<ElementFragmentAndAreaGradients> frags_w_grads_p = mesh._elementFragmentWithNode(0, e_idx, valuesPlus);
        std::vector<ElementFragmentAndAreaGradients> frags_w_grads_m = mesh._elementFragmentWithNode(0, e_idx, valuesMinus);

        Real num_col = (frags_w_grads_p[0].frag.A0 - frags_w_grads_m[0].frag.A0) / (2.0 * eps);
        Real ana_col = frags_w_grads[0].dA_dcutp1[d];

        Real num_col_alpha = (frags_w_grads_p[0].alpha - frags_w_grads_m[0].alpha) / (2.0 * eps);
        Real ana_col_alpha = frags_w_grads[0].dalpha_dcutp1[d];

        Real num_col_beta = (frags_w_grads_p[0].beta - frags_w_grads_m[0].beta) / (2.0 * eps);
        Real ana_col_beta = frags_w_grads[0].dbeta_dcutp1[d];

        std::cout << "DOF " << d << ", numerical: " << num_col << ", analytical: " << ana_col << ", error: " << std::abs(num_col - ana_col) << std::endl; 
        std::cout << "DOF " << d << ", alpha numerical: " << num_col_alpha << ", alpha nalytical: " << ana_col_alpha << ", error: " << std::abs(num_col_alpha - ana_col_alpha) << std::endl; 
        std::cout << "DOF " << d << ", beta numerical: " << num_col_beta << ", beta nalytical: " << ana_col_beta << ", error: " << std::abs(num_col_beta - ana_col_beta) << std::endl; 

    }
    
}