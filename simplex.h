#ifndef __SIMPLEX__
#define __SIMPLEX__
#include "tinyvec.h"
#include "mesh.h"

void calc_diff_area_face(const long local_face, const nym::Vector<nym::Vector<double, 3>, 4> & grad, const double volu_trans, double & surf_trans);
void tet_trans(const double *splx, nym::Vector<double, 3> &xyz, element &elem, node *nodes, double & volu_trans, nym::Vector<nym::Vector<double, 3>, 4> & grad);

void tri_trans(const double *splx, nym::Vector<double, 3> &xyz, face &tri, node *nodes, double & face_trans);

void lin_trans_1D(const double *splx, double &xyz, double seg_len, long seg_idx, double & line_trans);
void lin_trans(const double *splx, nym::Vector<double, 2> &xyz, edge_be &edge, node *nodes, node_be *nodes_be, double & line_trans, nym::Vector<nym::Vector<double, 2>, 2> & grad);
void lin_normal(face *faces, node *nodes, edge_be &edge, nym::Vector<nym::Vector<double, 2>, 2> & tangent, nym::Vector<double, 2> & normal_out);
#endif
