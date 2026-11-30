#include "mesh.hpp"

#include <gtsam/inference/Symbol.h>

#include <unordered_map>

Mesh::Mesh(Real side_length, unsigned num_elements_per_side, Real lambda, Real mu)
    : _lambda(lambda)
    , _mu(mu)
{
    Real elem_side_length = side_length / num_elements_per_side;
    // create square grid of nodes
    _nodes.reserve(2*(num_elements_per_side+1)*(num_elements_per_side+1));
    for (unsigned i = 0 ; i < num_elements_per_side+1; i++)
    {
        for (unsigned j = 0; j < num_elements_per_side+1; j++)
        {
            _nodes.emplace_back(i*elem_side_length, j*elem_side_length);
        }
    }

    // duplicate nodes to create phantom nodes
    _initial_num_nodes = _nodes.size();
    for (unsigned i = 0; i < _initial_num_nodes; i++)
    {
        _nodes.push_back(_nodes[i]);
    }

    // save initial mesh state
    _initial_nodes = _nodes;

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
    Dm.col(0) = _nodes[n2] - _nodes[n1];
    Dm.col(1) = _nodes[n3] - _nodes[n1];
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
    _node_elements.resize(_nodes.size());
    _adjacent_nodes.clear();
    _adjacent_nodes.resize(_nodes.size());
    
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
            _adjacent_nodes[elem.nodes[k]].push_back(elem.nodes[_initial_num_nodes + i2]);
            _adjacent_nodes[elem.nodes[k]].push_back(elem.nodes[_initial_num_nodes + i3]);


            // add element to node-element adjacency for phantom node
            _node_elements[_initial_num_nodes + elem.nodes[k]].push_back(i);
            
            // add other nodes to node-node adjacency for phantom node
            _adjacent_nodes[_initial_num_nodes + elem.nodes[k]].push_back(elem.nodes[i2]);
            _adjacent_nodes[_initial_num_nodes + elem.nodes[k]].push_back(elem.nodes[i3]);
            _adjacent_nodes[_initial_num_nodes + elem.nodes[k]].push_back(elem.nodes[_initial_num_nodes + i2]);
            _adjacent_nodes[_initial_num_nodes + elem.nodes[k]].push_back(elem.nodes[_initial_num_nodes + i3]);
        }
    }

    // add the node itself and dedupe node-node adjacency 
    for (unsigned i = 0; i < _nodes.size(); i++)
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
        std::optional<TriangleElementFragment> frag_opt = _elementFragmentWithNode(n_idx, e_idx, values);
        if (frag_opt.has_value())
        {
            const TriangleElementFragment& frag = frag_opt.value();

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
            ret.force += force.block<2,1>(2*local_idx, 0);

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
        }
    }

    /** TODO: (11/30/26) Calculate Jacobians wrt cut parameters */

    return ret;
}

std::optional<TriangleElementFragment> Mesh::_elementFragmentWithNode(unsigned n_idx, unsigned e_idx, const gtsam::Values& values) const
{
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
        // t defined as going from lower index (n1) to higher index (n2)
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
        // check if the node of interest is in the element nodes
        bool has_node = false;
        for (unsigned k = 0; k < 3; k++)
        {
            if (elem.nodes[k] == n_idx)
            {
                has_node = true;
                break;
            }
        }

        // if not, no fragment affects the node of interest
        if (!has_node)
            return std::nullopt;

        // otherwise, add the fragment
        TriangleElementFragment f;
        f.A0 = elem.A0;
        f.nodes[0] = elem.nodes[0];
        f.nodes[1] = elem.nodes[1];
        f.nodes[2] = elem.nodes[2];
        f.region_barys = { Vec2r(0,0), Vec2r(1,0), Vec2r(0,1) };
        return f;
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
                bool v_pos = sd[orig] > 0;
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

        // create the two element fragments created by this cut through the element
        auto frag1 = make_fragment(L_pos, { V[L], P_LA, P_BL } );
        if (frag1.first)
            return frag1.second;
        
        auto frag2 = make_fragment(!L_pos, { P_LA, V[A], V[B], P_BL });
        if (frag2.first)
            return frag2.second;

        return std::nullopt;
    }
}


MatXr Mesh::assembleStiffnessMatrix(const gtsam::Values& values) const
{
    // iterate through elements, compute elemental stiffness matrices, and scatter
    MatXr K = MatXr::Zero(_nodes.size()*2, _nodes.size()*2);
    for (unsigned e_idx = 0; e_idx < _elements.size(); e_idx++)
    {
        const TriangleElement& elem = _elements[e_idx];

        /** TODO: iterate over fragments, not just elements */
        for (const auto& frag : elem.fragments)
        {
            Mat6r Ke = _elementFragmentStiffnessMatrix(elem, frag, values);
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
    VecXr f = VecXr::Zero(_nodes.size()*2);
    for (unsigned e_idx = 0; e_idx < _elements.size(); e_idx++)
    {
        const TriangleElement& elem = _elements[e_idx];

        for (const auto& frag : elem.fragments)
        {
            Vec6r fe = _elementFragmentInternalForce(elem, frag, values);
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

void Mesh::addCut(const Cut& cut)
{
    _cuts.push_back(cut);

    const Vec2r d = cut.p2 - cut.p1;
    const Real len2 = d.dot(d);
    const Real len = std::sqrt(len2);
    const Vec2r n(d[1] / len, -d[0] / len);   // unit normal
    const Real eps = 1e-9 * len;

    // loop through nodes and compute signed distance of node relative to cut
    std::vector<Real> sd(_initial_nodes.size());
    for (unsigned n_idx = 0; n_idx < sd.size(); n_idx++)
    {
        Real sd_i = n.dot(_initial_nodes[n_idx] - cut.p1);
        if (std::abs(sd_i) < eps) sd_i = eps;   // snap nodes to one side of cut
        sd[n_idx] = sd_i;
    }

    // loop through edges and find cut edges
    // if cut, calculate interpolation parameter where intersection is
    std::unordered_map<Edge, Real, EdgeHash> cut_edges;
    for (const Edge& e : _edges)
    {
        Real sd1 = sd[e.n1];
        Real sd2 = sd[e.n2];

        // both nodes on the same "side" of the cut, continue
        if ((sd1 > 0) == (sd2 > 0))
            continue;

        // get location of cut as interpolation parameter in (0,1)
        // t defined as going from lower index (n1) to higher index (n2)
        Real t = sd1 / (sd1 - sd2);

        // ensure that the cut makes it through this edge
        Vec2r p = _initial_nodes[e.n1] + t * (_initial_nodes[e.n2] - _initial_nodes[e.n1]);
        Real tau = (p - cut.p1).dot(d) / len2;
        if (tau < 0 || tau > 1)
            continue;

        cut_edges[e] = t;
    }

    // create phantom nodes lazily, one per original node
    std::vector<int> phantom_of(sd.size(), -1);
    auto get_phantom = [&](unsigned i) -> unsigned {
        if (phantom_of[i] < 0)
        {
            phantom_of[i] = _nodes.size();
            _nodes.push_back(_nodes[i]);
            _initial_nodes.push_back(_initial_nodes[i]);
        }
        return static_cast<unsigned>(phantom_of[i]);
    };

    // barycentric coordinates of vertices
    const Vec2r V[3] = { Vec2r(0, 0), Vec2r(1, 0), Vec2r(0, 1) };

    // loop through elements and identify which ones have been fully cut (2 edges intersected by the cut)
    // for elements that have been fully cut, compute the element fragments
    for (auto& el : _elements)
    {
        bool is_cut[3];
        Real t_edge[3];
        unsigned num_cut = 0;
        for (unsigned k = 0; k < 3; k++)
        {
            // edge k in the element goes from node k to (k+1)%3 
            unsigned a = el.nodes[k];
            unsigned b = el.nodes[(k+1)%3];

            // check if this edge has been cut
            auto it = cut_edges.find(Edge(a,b));
            is_cut[k] = (it != cut_edges.end());

            // if so, store the intersection point
            if (is_cut[k])
            {
                num_cut++;
                t_edge[k] = (a < b) ? it->second : 1 - it->second;
            }
        }
        
        if (num_cut < 2)
            continue;

        assert(num_cut == 2);

        // the uncut edge
        unsigned u = !is_cut[0] ? 0 : (!is_cut[1] ? 1 : 2);
        // the lone vertex
        int L = (u + 2) % 3;
        // the other vertices
        int A = (L + 1) % 3;
        int B = (L + 2) % 3;

        // edge L goes L->A, edge B goes B->L
        Vec2r P_LA = V[L] + t_edge[L] * (V[A] - V[L]);
        Vec2r P_BL = V[B] + t_edge[B] * (V[L] - V[B]);

        // whether or not L is on "positive" side of cut
        bool L_pos = sd[el.nodes[L]] > 0;

        // helper to make element fragment
        auto make_fragment = [&](bool side_pos, std::vector<Vec2r> poly)
        {
            TriangleElementFragment frag;
            for (unsigned v = 0; v < 3; v++)
            {
                unsigned orig = el.nodes[v];
                bool v_pos = sd[orig] > 0;
                // if vertex i in the element is on the same side of the cut, use the original node
                // otherwise, use the phantom node instead of the original node
                frag.nodes[v] = (v_pos == side_pos) ? orig : get_phantom(orig);    // creates a phantom if not created already
            }

            // check for fixed edges - if the newly created fragment overlaps a fixed edge, we must constrain the newly created phantom node
            for (unsigned k = 0; k < 3; k++)
            {
                unsigned a = k;
                unsigned b = (k+1)%3;
                if (_nodes_w_displacement_BCs.count(el.nodes[a]) + _nodes_w_displacement_BCs.count(el.nodes[b]) < 2)
                    continue;
                bool on_edge = (poly.size() == 3 && k != u)     // for the triangle fragment, it is on the edge unless k is the uncut edge
                                || (poly.size() == 4);          // the quad fragment is on all 3 edges of the original triangle
                
                // the fragment is on the edge, and it is fixed
                if (on_edge)
                {
                    // mark nodes as being fixed
                    _nodes_w_displacement_BCs.insert(frag.nodes[a]);
                    _nodes_w_displacement_BCs.insert(frag.nodes[b]);
                    // set node positions to their prescribed values
                    _nodes[frag.nodes[a]] = _nodes[el.nodes[a]];
                    _nodes[frag.nodes[b]] = _nodes[el.nodes[b]];
                }
            }

            frag.A0 = 2 * el.A0 * _polygonArea(poly);
            frag.region_barys = std::move(poly);
            return frag;
        };

        el.fragments.clear();
        // create the two element fragments created by this cut through the element
        el.fragments.push_back(make_fragment(L_pos, { V[L], P_LA, P_BL } ));
        el.fragments.push_back(make_fragment(!L_pos, { P_LA, V[A], V[B], P_BL }));

        assert(std::abs(el.fragments[0].A0 + el.fragments[1].A0 - el.A0) < 1e-9 * el.A0);
    }
}