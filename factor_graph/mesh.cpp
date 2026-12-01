#include "mesh.hpp"

#include <gtsam/inference/Symbol.h>

#include <unordered_map>

Mesh::Mesh(Real side_length, unsigned num_elements_per_side, Real lambda, Real mu)
    : _lambda(lambda)
    , _mu(mu)
{
    Real elem_side_length = side_length / num_elements_per_side;
    // create square grid of nodes
    _initial_nodes.reserve(2*(num_elements_per_side+1)*(num_elements_per_side+1));
    for (unsigned i = 0 ; i < num_elements_per_side+1; i++)
    {
        for (unsigned j = 0; j < num_elements_per_side+1; j++)
        {
            _initial_nodes.emplace_back(i*elem_side_length, j*elem_side_length);
        }
    }

    // duplicate nodes to create phantom nodes
    _initial_num_nodes = _initial_nodes.size();
    for (unsigned i = 0; i < _initial_num_nodes; i++)
    {
        _initial_nodes.push_back(_initial_nodes[i]);
    }

    // create elements for square mesh
    // iterate through the grid and create two triangles per square
    _elements.reserve(num_elements_per_side*num_elements_per_side);
    for (unsigned i = 0; i < num_elements_per_side; i++)
    {
        for (unsigned j = 0; j < num_elements_per_side; j++)
        {
            unsigned s1 = j*(num_elements_per_side+1) + i;
            unsigned s2 = j*(num_elements_per_side+1) + i + 1;
            unsigned s3 = (j+1)*(num_elements_per_side+1) + i + 1;
            unsigned s4 = (j+1)*(num_elements_per_side+1) + i;

            _createElement(s1, s2, s3);
            _createElement(s1, s3, s4);
        }
    }

    // create the edges list
    _createEdgesList();

    // create adjacency structures
    _createAdjacencyStructures();
}

void Mesh::_createElement(unsigned n1, unsigned n2, unsigned n3)
{
    TriangleElement new_elem;
    new_elem.nodes[0] = n1;
    new_elem.nodes[1] = n2;
    new_elem.nodes[2] = n3;
    
    // compute the undeformed edge matrix for future deformation gradient computation
    Mat2r Dm;
    Dm.col(0) = _initial_nodes[n2] - _initial_nodes[n1];
    Dm.col(1) = _initial_nodes[n3] - _initial_nodes[n1];
    new_elem.Dm_inv = Dm.inverse();

    // element undeformed area
    new_elem.A0 = 0.5*std::abs(Dm.determinant());

    // create a single fragment for the element
    TriangleElementFragment f;
    f.A0 = new_elem.A0;
    f.nodes[0] = new_elem.nodes[0];
    f.nodes[1] = new_elem.nodes[1];
    f.nodes[2] = new_elem.nodes[2];
    f.region_barys = { Vec2r(0,0), Vec2r(1,0), Vec2r(0,1) };
    new_elem.fragments.push_back(f);

    _elements.push_back(std::move(new_elem));
}

void Mesh::_createEdgesList()
{
    _edges.clear();
    for (const auto& elem : _elements)
    {
        _edges.emplace(elem.nodes[0], elem.nodes[1]);
        _edges.emplace(elem.nodes[0], elem.nodes[2]);
        _edges.emplace(elem.nodes[1], elem.nodes[2]);
    }
}

void Mesh::_createAdjacencyStructures()
{
    _node_elements.clear();
    _node_elements.resize(_initial_nodes.size());
    _adjacent_nodes.clear();
    _adjacent_nodes.resize(_initial_nodes.size());
    
    // loop through elements
    for (unsigned i = 0; i < _elements.size(); i++)
    {
        const TriangleElement& elem = _elements[i];

        for (unsigned k = 0; k < 3; k++)
        {
            // add element to node-element adjacency
            _node_elements[elem.nodes[k]].push_back(i);

            // add other nodes to node-node adjacency (including phantom nodes)
            unsigned i2 = (k+1)%3;
            unsigned i3 = (k+2)%3;
            _adjacent_nodes[elem.nodes[k]].push_back(elem.nodes[i2]);
            _adjacent_nodes[elem.nodes[k]].push_back(elem.nodes[i3]);
            _adjacent_nodes[elem.nodes[k]].push_back(_initial_num_nodes + elem.nodes[i2]);
            _adjacent_nodes[elem.nodes[k]].push_back(_initial_num_nodes + elem.nodes[i3]);


            // add element to node-element adjacency for phantom node
            _node_elements[_initial_num_nodes + elem.nodes[k]].push_back(i);
            
            // add other nodes to node-node adjacency for phantom node
            _adjacent_nodes[_initial_num_nodes + elem.nodes[k]].push_back(elem.nodes[i2]);
            _adjacent_nodes[_initial_num_nodes + elem.nodes[k]].push_back(elem.nodes[i3]);
            _adjacent_nodes[_initial_num_nodes + elem.nodes[k]].push_back(_initial_num_nodes + elem.nodes[i2]);
            _adjacent_nodes[_initial_num_nodes + elem.nodes[k]].push_back(_initial_num_nodes + elem.nodes[i3]);
        }
    }

    // add the node itself and dedupe node-node adjacency 
    for (unsigned i = 0; i < _initial_nodes.size(); i++)
    {
        // add the node itself
        std::vector<unsigned>& adj_nodes = _adjacent_nodes[i];
        adj_nodes.push_back(i);

        // dedupe
        std::sort(adj_nodes.begin(), adj_nodes.end());
        adj_nodes.erase(std::unique(adj_nodes.begin(), adj_nodes.end()), adj_nodes.end());
    }
}

Real _polygonArea(const std::vector<Vec2r>& poly)
{
    Real a = 0;
    for (size_t i = 0; i < poly.size(); i++) 
    {
        const Vec2r& p = poly[i];
        const Vec2r& q = poly[(i + 1) % poly.size()];
        a += p[0] * q[1] - q[0] * p[1];
    }
    return 0.5 * a;   // positive for CCW
}


ForceAndJacobians Mesh::nodeInternalForceAndJacobians(unsigned n_idx, const gtsam::Values& values) const
{
    ForceAndJacobians ret;
    ret.force = Vec2r::Zero();

    // get adjacent elements
    const std::vector<unsigned>& adj_elems = _node_elements[n_idx];

    // loop through adjacent elements and find fragments that include the node we care about
    std::vector<TriangleElementFragment> connected_fragments;
    for (const unsigned& e_idx : adj_elems)
    {
        std::vector<ElementFragmentAndAreaGradients> frags_w_grads = _elementFragmentWithNode(n_idx, e_idx, values);
        for (const auto& frag_w_grads : frags_w_grads)
        {
            if (frag_w_grads.has_node)
            {
                const TriangleElementFragment& frag = frag_w_grads.frag;

                // find local index of node in the fragment's nodes
                unsigned local_idx = 0;
                for (unsigned k = 0; k < 3; k++)
                {
                    if (n_idx == frag.nodes[k])
                    {
                        local_idx = k;
                        break;
                    }
                }

                // calculate internal force for the fragment
                Vec6r force = _elementFragmentInternalForce(_elements[e_idx], frag, values);
                Vec2r local_force = force.block<2,1>(2*local_idx, 0);
                ret.force += local_force;

                // calculate stiffness matrix for the fragment
                Mat6r stiffness = _elementFragmentStiffnessMatrix(_elements[e_idx], frag, values);
                for (unsigned k = 0; k < 3; k++)
                {
                    Jacobian2 jac;
                    jac.v1 = gtsam::Symbol('n', n_idx);
                    jac.v2 = gtsam::Symbol('n', frag.nodes[k]);
                    jac.J = stiffness.block<2,2>(2*local_idx, 2*k);
                    ret.jacobians.push_back(jac);
                }

                // calculate Jacobians wrt cut parameters
                Jacobian2 jac_cutp1;
                jac_cutp1.v1 = gtsam::Symbol('n', n_idx);
                jac_cutp1.v2 = gtsam::Symbol('c', 0);
                jac_cutp1.J = local_force/frag.A0 * frag_w_grads.dA_dcutp1.transpose();
                ret.jacobians.push_back(jac_cutp1);

                Jacobian2 jac_cutp2;
                jac_cutp2.v1 = gtsam::Symbol('n', n_idx);
                jac_cutp2.v2 = gtsam::Symbol('c', 1);
                jac_cutp2.J = local_force/frag.A0 * frag_w_grads.dA_dcutp2.transpose();
                ret.jacobians.push_back(jac_cutp2);
            }
        }
    }

    return ret;
}

std::vector<ElementFragmentAndAreaGradients> Mesh::_elementFragmentWithNode(unsigned n_idx, unsigned e_idx, const gtsam::Values& values) const
{
    std::vector<ElementFragmentAndAreaGradients> ret_vec;
    const TriangleElement& elem = _elements[e_idx];

    // get cut parameters
    const Vec2r& cut_p1 = values.at<Vec2r>(gtsam::Symbol('c', 0));
    const Vec2r& cut_p2 = values.at<Vec2r>(gtsam::Symbol('c', 1));

    // cut precomputations
    const Vec2r d = cut_p2 - cut_p1;
    const Real len2 = d.dot(d);
    const Real len = std::sqrt(len2);
    const Vec2r n(d[1] / len, -d[0] / len);   // unit normal
    const Real eps = 1e-9 * len;

    // loop through element nodes and compute signed distance of node relative to cut
    Real sd[3];
    for (unsigned k = 0; k < 3; k++)
    {
        Real sd_i = n.dot(_initial_nodes[elem.nodes[k]] - cut_p1);
        if (std::abs(sd_i) < eps)   sd_i = eps; // snap nodes to one side of cut
        sd[k] = sd_i;
    }

    // find which edges have been cut
    bool is_cut[3];
    Real t_edge[3];
    int num_cut = 0;
    for (unsigned k = 0; k < 3; k++)
    {
        unsigned n1 = elem.nodes[k];
        unsigned n2 = elem.nodes[(k+1)%3];

        Real sd1 = sd[k];
        Real sd2 = sd[(k+1)%3];

        // both nodes on the same "side" of the cut, continue
        if ( (sd1 > 0) == (sd2 > 0) )
        {
            is_cut[k] = false;
            continue;
        }

        // get location of cut as interpolation parameter in (0,1)
        // t defined as going from k to (k+1)%3
        Real t = sd1 / (sd1 - sd2);

        // ensure that the cut makes it through this edge
        Vec2r p = _initial_nodes[n1] + t * (_initial_nodes[n2] - _initial_nodes[n1]);
        Real tau = (p - cut_p1).dot(d) / len2;
        if (tau < 0 || tau > 1)
        {
            is_cut[k] = false;
            continue;
        }
        
        // if we get to here, the edge is cut
        is_cut[k] = true;
        t_edge[k] = t;
        num_cut++;
    }

    // element is not fully cut
    // single fragment: the element itself
    if (num_cut < 2)
    {
        ElementFragmentAndAreaGradients ret;
        ret.has_node = false;

        // check if the node of interest is in the element nodes
        for (unsigned k = 0; k < 3; k++)
        {
            if (elem.nodes[k] == n_idx)
            {
                ret.has_node = true;
                break;
            }
        }

        // add the fragment
        TriangleElementFragment f;
        f.A0 = elem.A0;
        f.nodes[0] = elem.nodes[0];
        f.nodes[1] = elem.nodes[1];
        f.nodes[2] = elem.nodes[2];
        f.region_barys = { Vec2r(0,0), Vec2r(1,0), Vec2r(0,1) };

        ret.frag = f;
        // area of the fragment is not affect by cut parameters
        ret.dA_dcutp1 = Vec2r::Zero();
        ret.dA_dcutp2 = Vec2r::Zero();

        // add to the vector and return
        ret_vec.push_back(ret);
        return ret_vec;
    }
    // element is cut
    // create the resulting fragments
    else
    {
        // barycentric coordinates of vertices
        const Vec2r V[3] = { Vec2r(0, 0), Vec2r(1, 0), Vec2r(0, 1) };

        // the uncut edge
        unsigned u = !is_cut[0] ? 0 : (!is_cut[1] ? 1 : 2);
        // the lone vertex
        unsigned L = (u + 2) % 3;
        // the other vertices
        unsigned A = (L + 1) % 3;
        unsigned B = (L + 2) % 3;

        // edge L goes L->A, edge B goes B->L
        Vec2r P_LA = V[L] + t_edge[L] * (V[A] - V[L]);
        Vec2r P_BL = V[B] + t_edge[B] * (V[L] - V[B]);

        // compute dA1/da and dA1/db
        // helper function that returns the "skew" 1x2 matrix
        auto skew2 = [](const Vec2r& v)
        {
            return Vec2r(-v[1], v[0]);
        };
        
        // interpolation parameters in terms of edge LA (alpha) and edge LB (beta)
        Real alpha = t_edge[L];
        Real beta = 1 - t_edge[B];

        // get nodal values
        const Vec2r& p0 = _initial_nodes[elem.nodes[L]];
        const Vec2r& p1 = _initial_nodes[elem.nodes[A]];
        const Vec2r& p2 = _initial_nodes[elem.nodes[B]];
        Real D_alpha = (p1 - p0).cross(d);
        Real D_beta = (p2 - p0).cross(d);
        Real N = (cut_p1 - p0).cross(d);

        // std::cout << "N/D_alpha: " << N/D_alpha << ", alpha: " << alpha << std::endl;
        // std::cout << "N/D_beta: " << N/D_beta << ", beta: " << beta << std::endl;

        // gradients of interpolation parameters wrt cut parameters
        Vec2r dalpha_da = 1/D_alpha * (N*skew2(p1 - p0)/D_alpha - skew2(cut_p1 - p0) - skew2(d));
        Vec2r dalpha_db = 1/D_alpha * (N*skew2(p0 - p1)/D_alpha + skew2(cut_p1 - p0));
        Vec2r dbeta_da = 1/D_beta * (N*skew2(p2 - p0)/D_beta - skew2(cut_p1 - p0) - skew2(d));
        Vec2r dbeta_db = 1/D_beta * (N*skew2(p0 - p2)/D_beta + skew2(cut_p1 - p0));
        
        
        // std::cout << "dalpha_da: " << dalpha_da.transpose() << std::endl;
        // std::cout << "dalpha_db: " << dalpha_db.transpose() << std::endl;
        // std::cout << "dbeta_da: " << dbeta_da.transpose() << std::endl;
        // std::cout << "dbeta_db: " << dbeta_db.transpose() << std::endl;

        // gradient of fragment 1 (triangle) area wrt cut parameters
        // dA2_da = -dA1_da and dA2_db = -dA1_db
        Vec2r dA1_da = elem.A0*(beta*dalpha_da + alpha*dbeta_da);
        Vec2r dA1_db = elem.A0*(beta*dalpha_db + alpha*dbeta_db);


        // whether or not L is on "positive" side of cut
        bool L_pos = sd[L] > 0;

        // helper to make element fragment
        auto make_fragment = [&](bool side_pos, std::vector<Vec2r> poly)
        {
            bool has_node = false;
            TriangleElementFragment frag;
            for (unsigned v = 0; v < 3; v++)
            {
                unsigned orig = elem.nodes[v];
                unsigned phant = _initial_num_nodes + orig;
                bool v_pos = sd[v] > 0;
                // if vertex i in the element is on the same side of the cut, use the original node
                // otherwise, use the phantom node instead of the original node
                frag.nodes[v] = (v_pos == side_pos) ? orig : phant;    // creates a phantom if not created already

                if (frag.nodes[v] == n_idx)
                    has_node = true;
            }

            frag.A0 = 2 * elem.A0 * _polygonArea(poly);
            frag.region_barys = std::move(poly);
            return std::make_pair(has_node, frag);
        };

        // struct with return info
        

        // create the two element fragments created by this cut through the element
        auto frag1 = make_fragment(L_pos, { V[L], P_LA, P_BL } );
        ElementFragmentAndAreaGradients ret1;
        ret1.has_node = frag1.first;
        ret1.frag = frag1.second;
        ret1.alpha = alpha;
        ret1.beta = beta;
        ret1.dalpha_dcutp1 = dalpha_da;
        ret1.dbeta_dcutp1 = dbeta_da;
        ret1.dA_dcutp1 = dA1_da;
        ret1.dA_dcutp2 = dA1_db;
        
        auto frag2 = make_fragment(!L_pos, { P_LA, V[A], V[B], P_BL });
        ElementFragmentAndAreaGradients ret2;
        ret2.has_node = frag2.first;
        ret2.frag = frag2.second;
        ret2.alpha = alpha;
        ret2.beta = beta;
        ret2.dalpha_dcutp1 = dalpha_da;
        ret2.dbeta_dcutp1 = dbeta_da;
        ret2.dA_dcutp1 = -dA1_da;
        ret2.dA_dcutp2 = -dA1_db;

        ret_vec.push_back(ret1);
        ret_vec.push_back(ret2);
        return ret_vec;
    }
}


MatXr Mesh::assembleStiffnessMatrix(const gtsam::Values& values) const
{
    // iterate through elements, compute elemental stiffness matrices, and scatter
    MatXr K = MatXr::Zero(_initial_nodes.size()*2, _initial_nodes.size()*2);
    for (unsigned e_idx = 0; e_idx < _elements.size(); e_idx++)
    {
        std::cout << "\nElement " << e_idx << std::endl;
        std::vector<ElementFragmentAndAreaGradients> frags_w_grads = _elementFragmentWithNode(0, e_idx, values);
        for (const auto& frag_w_grads : frags_w_grads)
        {
            const auto& frag = frag_w_grads.frag;
            Mat6r Ke = _elementFragmentStiffnessMatrix(_elements[e_idx], frag, values);
            std::cout << "Ke:\n" << Ke << std::endl;
            for (unsigned i = 0; i < 3; i++)
            {
                for (unsigned j = 0; j < 3; j++)
                {
                    K.block<2,2>(2*frag.nodes[i], 2*frag.nodes[j]) += Ke.block<2,2>(2*i, 2*j);
                }
            }
        }
    }

    return K;
}

VecXr Mesh::assembleInternalForces(const gtsam::Values& values) const
{
    // iterate through elements, compute internal forces, and scatter
    VecXr f = VecXr::Zero(_initial_nodes.size()*2);
    for (unsigned e_idx = 0; e_idx < _elements.size(); e_idx++)
    {
        std::vector<ElementFragmentAndAreaGradients> frags_w_grads = _elementFragmentWithNode(0, e_idx, values);
        for (const auto& frag_w_grads : frags_w_grads)
        {
            const auto& frag = frag_w_grads.frag;

            Vec6r fe = _elementFragmentInternalForce(_elements[e_idx], frag, values);
            for (unsigned i = 0; i < 3; i++)
            {
                f.block<2,1>(2*frag.nodes[i], 0) += fe.block<2,1>(2*i, 0);
            }
        }
        
    }

    return f;
}


Vec6r Mesh::_elementFragmentInternalForce(const TriangleElement& elem, const TriangleElementFragment& frag, const gtsam::Values& values) const
{
    // get current nodal positions
    const Vec2r& p1 = values.at<Vec2r>(gtsam::Symbol('n', frag.nodes[0]));
    const Vec2r& p2 = values.at<Vec2r>(gtsam::Symbol('n', frag.nodes[1]));
    const Vec2r& p3 = values.at<Vec2r>(gtsam::Symbol('n', frag.nodes[2]));

    // calculate deformation gradient
    Mat2r Ds;
    Ds.col(0) = p2 - p1;
    Ds.col(1) = p3 - p1;
    Mat2r F = Ds * elem.Dm_inv;

    // calculate first Piola-Kirchhoff stress (dE/dF)
    Real J = F.determinant();
    Mat2r P = _lambda*(J - 1 - _mu/_lambda)*J*F.transpose().inverse() + _mu*F;
    
    // compute internal forces
    Mat2r G = P*elem.Dm_inv.transpose();
    Vec6r force;
    force.block<2,1>(0,0) = -frag.A0 * (G.col(0) + G.col(1));
    force.block<2,1>(2,0) = frag.A0 * G.col(0);
    force.block<2,1>(4,0) = frag.A0 * G.col(1); 
    return force;
}

Mat6r Mesh::_elementFragmentStiffnessMatrix(const TriangleElement& elem, const TriangleElementFragment& frag, const gtsam::Values& values) const
{
    // get current nodal positions
    const Vec2r& p1 = values.at<Vec2r>(gtsam::Symbol('n', frag.nodes[0]));
    const Vec2r& p2 = values.at<Vec2r>(gtsam::Symbol('n', frag.nodes[1]));
    const Vec2r& p3 = values.at<Vec2r>(gtsam::Symbol('n', frag.nodes[2]));

    // calculate deformation gradient
    Mat2r Ds;
    Ds.col(0) = p2 - p1;
    Ds.col(1) = p3 - p1;
    Mat2r F = Ds * elem.Dm_inv;
    Mat2r F_invT = F.transpose().inverse();
    Real J = F.determinant();

    // shape function gradient matrix
    Eigen::Matrix<Real, 3, 2> gradN;
    gradN.block<2,2>(1,0) = elem.Dm_inv;
    gradN.row(0) = -gradN.row(1) - gradN.row(2);

    // strain-displacement matrix
    Eigen::Matrix<Real, 4, 6> B = Eigen::Matrix<Real, 4, 6>::Zero();
    for (unsigned i = 0; i < 3; i++)
    {
        B(0, 2*i) = gradN(i, 0);
        B(1, 2*i) = gradN(i, 1);
        B(2, 2*i+1) = gradN(i, 0);
        B(3, 2*i+1) = gradN(i, 1);
    }

    // material tangent
    Mat4r C;
    for (unsigned i = 0; i < 2; i++)
    {
        for (unsigned A = 0; A < 2; A++)
        {
            unsigned p = 2*i + A;

            for (unsigned j = 0; j < 2; j++)
            {
                for (unsigned B = 0; B < 2; B++)
                {
                    unsigned q = 2*j + B;

                    C(p,q) = _lambda * (2*J - 1 - _mu/_lambda) * J * F_invT(i, A) * F_invT(j, B)
                            - _lambda * (J - 1 - _mu/_lambda) * J * F_invT(i, B) * F_invT(j, A)
                            + _mu * (i == j) * (A == B);
                }
            }
        }
    }

    Mat6r Ke = frag.A0 * B.transpose() * C * B;
    return Ke;
}