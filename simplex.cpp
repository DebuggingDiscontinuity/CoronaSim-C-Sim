#include "simplex.h"
#include "tinymat.h"
#include "subs.h"

void calc_diff_area_face(const long local_face, const nym::Vector<nym::Vector<double, 3>, 4> & grad, const double volu_trans, double & surf_trans)
{
  const long oppn = 3 - local_face;
  const double veclen = sqrt(dot(grad(oppn), grad(oppn)));
  surf_trans = volu_trans * veclen;
  if (surf_trans < 0.0) printf("Error diff area: %f\n", surf_trans);
}

void tet_trans(const double *splx, nym::Vector<double, 3> &xyz, element &elem, node *nodes, double & volu_trans, nym::Vector<nym::Vector<double, 3>, 4> & grad)
{
  nym::Matrix<double, 10, 3> elnodes;
  // Store the elemental node coordinates locally
  for (long i = 0; i < 4; ++i) {
    const long node_id = elem.vertices[i]; // c-style
    for (long j = 0; j < 3; ++j) {
      elnodes(i, j) = nodes[node_id].coords[j];
    }
  }

  for (long i = 0; i < 6; ++i) {
    long node_id = elem.edge_midnodes[i]; // kdz, 09/03/2014
    for (long j = 0; j < 3; ++j) {
      elnodes(4 + i, j) = nodes[node_id].coords[j];
    }
  }

  // Calculate the corresponding xyz coordinates:
  for (long i = 0; i < 3; ++i) xyz[i] = 0.0;
  for (long i = 0; i < 4; ++i) {
    for (long j = 0; j < 3; ++j) {
      xyz[j] += (2.0*splx[i] * splx[i] - splx[i])*elnodes(i, j);
    }
  }

  for (long i = 0; i < 6; ++i) {
    long n1 = e2v[i][0], n2 = e2v[i][1];
    for (long j = 0; j < 3; ++j) {
      xyz[j] += 4.0*splx[n1] * splx[n2] * elnodes(i + 4, j);
    }
  }

  nym::Matrix<double, 3, 3> jcob, jcob_inv;
  nym::Matrix<double, 4, 3> du_du;

  du_du = -1.0, -1.0, -1.0,
        1.0, 0.0, 0.0,
        0.0, 1.0, 0.0,
        0.0, 0.0, 1.0;

  for (long i = 0; i < 3; ++i) {
    for (long j = 0; j < 3; ++j) {
      jcob(i, j) = (4 * splx[i+1] - 1)*elnodes(i+1, j) - (4.0*splx[0] - 1)*elnodes(0, j);
    }
  }

  for (long i = 0; i < 6; ++i) {
    long n1 = e2v[i][0], n2 = e2v[i][1];
    for (long j = 0; j < 3; ++j) {
      for (long k = 0; k < 3; ++k) {
        jcob(j, k) += 4 * (splx[n1] * du_du(n2, j) + splx[n2] * du_du(n1, j))*elnodes(4 + i, k);
      }
    }
  }

  double jcob_det;
  matrix_inv(jcob, jcob_det, jcob_inv);
  volu_trans = fabs(jcob_det);

  for (long i = 0; i < 3; ++i)
    for (long j = 0; j < 3; ++j)
      grad(i+1)(j) = jcob_inv(j, i);
  grad(0) = -grad(1) - grad(2) - grad(3);
}



void tri_trans(const double *splx, nym::Vector<double, 3> &xyz, face &tri, node *nodes, double & face_trans)
{
  nym::Matrix<double, 6, 3> elnodes;
  // Store the elemental node coordinates locally
  for (long i = 0; i < 3; ++i) {
    const long node_id = tri.vertices[i]; // c-style
    for (long j = 0; j < 3; ++j) {
      elnodes(i, j) = nodes[node_id].coords[j];
    }
  }

  for (long i = 0; i < 3; ++i) {
    long node_id = tri.edge_midnodes[i];
    for (long j = 0; j < 3; ++j) {
      elnodes(3 + i, j) = nodes[node_id].coords[j];
    }
  }

  // Calculate the corresponding xyz coordinates:
  for (long i = 0; i < 3; ++i) xyz[i] = 0.0;
  for (long i = 0; i < 3; ++i) {
    for (long j = 0; j < 3; ++j) {
      xyz[j] += (2.0 * splx[i] * splx[i] - splx[i])*elnodes(i, j);
    }
  }

  for (long i = 0; i < 3; ++i) {
    long n1 = t_e2v[i][0], n2 = t_e2v[i][1];
    for (long j = 0; j < 3; ++j) {
      xyz[j] += 4.0 * splx[n1] * splx[n2] * elnodes(i + 3, j);
    }
  }

  nym::Vector<double,3> r1, r2, jac;

  for (long j = 0; j < 3; ++j) {
    r1[j] =  (4*splx[0]-1.0)*elnodes(0,j) - (4.0*splx[2]-1.0)*elnodes(2,j)
            + 4*splx[1]*(elnodes(3,j)-elnodes(4,j)) - 4*(splx[0]-splx[2])*elnodes(5,j);
    r2[j] =  (4*splx[1]-1.0)*elnodes(1,j) - (4.0*splx[2]-1.0)*elnodes(2,j)
            + 4*splx[0]*(elnodes(3,j)-elnodes(5,j)) - 4*(splx[1]-splx[2])*elnodes(4,j);
  }
  jac = cross(r1,r2);
  face_trans = sqrt(jac[0]*jac[0]+jac[1]*jac[1]+jac[2]*jac[2]);
}



void lin_trans_1D(const double *splx, double &xyz, double seg_len, long seg_idx, double & line_trans)
{
  nym::Vector<double, 3> elnodes;
  // Store the elemental node coordinates locally
  elnodes(0) = seg_len *  seg_idx;
  elnodes(1) = seg_len * (seg_idx+1);
  elnodes(2) = seg_len * (seg_idx+0.5);

  // Calculate the corresponding xyz coordinates:
  xyz  = (2.0*splx[0] * splx[0] - splx[0])*elnodes(0);
  xyz += (2.0*splx[1] * splx[1] - splx[1])*elnodes(1);
  xyz +=  4.0*splx[0] * splx[1] * elnodes(2);

  double l;
  l = (4*splx[0]-1)*elnodes(0) - (4.0*splx[1]-1)*elnodes(1) + 4.0*(splx[1]-splx[0])*elnodes(2);
  line_trans = fabs(l);
}

void lin_trans(const double *splx, nym::Vector<double, 2> &xyz, edge_be &edge, node *nodes, node_be *nodes_be,
               double & line_trans, nym::Vector<nym::Vector<double, 2>, 2> & grad)
{
  nym::Matrix<double, 3, 3> elnodes;
  // Store the elemental node coordinates locally
  for (long i = 0; i < 2; ++i) {
    const long node_id = edge.nodes[i]; // c-style
    for (long j = 0; j < 3; ++j) {
      elnodes(i, j) = nodes_be[node_id].coords[j];
    }
  }

  for (long i = 0; i < 1; ++i) {
    long node_id = edge.midnodes[i];
    for (long j = 0; j < 3; ++j) {
      elnodes(2 + i, j) = nodes[node_id].coords[j];
    }
  }

  // Calculate the corresponding xyz coordinates:
  for (long i = 0; i < 2; ++i) xyz[i] = 0.0;
  for (long i = 0; i < 2; ++i)
    for (long j = 0; j < 2; ++j)
      xyz[j] += (2.0*splx[i] * splx[i] - splx[i])*elnodes(i, j);

  for (long j = 0; j < 2; ++j)
    xyz[j] += 4.0*splx[0] * splx[1] * elnodes(2, j);

  nym::Vector<double, 2> l;
  for (long i = 0; i < 2; ++i)
    l(i) = (4*splx[0]-1)*elnodes(0,i) - (4.0*splx[1]-1)*elnodes(1,i) + 4.0*(splx[1]-splx[0])*elnodes(2,i);

  line_trans = sqrt(l(0)*l(0)+l(1)*l(1));

  for (long i = 0; i < 2; ++i)
    grad(0)(i) = l(i)/line_trans;
  grad(1) = -grad(0);
}

void lin_normal(face *faces, node *nodes, edge_be &edge,
                nym::Vector<nym::Vector<double, 2>, 2> & tangent, nym::Vector<double, 2> & normal_out)
{
  long faceIdx, edgeLoc;
  double sign;
  if (edge.normal_sign == -1) {
    faceIdx = edge.face_internal; edgeLoc = edge.face_internal_edge_local; sign = -1.0;
  }
  else {
    faceIdx = edge.face_external; edgeLoc = edge.face_external_edge_local; sign =  1.0;
  }

  nym::Vector<double, 2> r; long node_id;
  node_id = faces[faceIdx].vertices[t_e2nv[edgeLoc]];
  r[0] = nodes[node_id].coords[0]; r[1] = nodes[node_id].coords[1];
  node_id = faces[faceIdx].vertices[t_e2v[edgeLoc][0]];
  r[0] -= nodes[node_id].coords[0]; r[1] -= nodes[node_id].coords[1];

  // n^ = l^ cross z^
  normal_out[0] = tangent[0][1]; normal_out[1] = - tangent[0][0]; // only need the first tangential direction

  if (normal_out[0]*r[0]+normal_out[1]*r[1]>0.0) normal_out *=   sign;
  else                                           normal_out *= - sign;
}


