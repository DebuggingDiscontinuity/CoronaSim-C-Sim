#ifndef __BASIS__
#define __BASIS__
#include <vector>
#include "tinyvec.h"

void node_func_point(nym::Vector<double,3> &s, long num_funcs, std::vector<double> &funcVal);

void surface_out_normal(long local_face, const nym::Vector<nym::Vector<double,3>,4> &grads,
                        nym::Vector<double,3> &normal);

void elem_func_point(nym::Vector<double,4> &s,
                     long num_funcs, long curl_power,
                     const nym::Vector<nym::Vector<double,3>,4> &b,
                     std::vector<nym::Vector<double,3> > &value_funcs, std::vector<bool> &g);

void elem_func_point(long opt, nym::Vector<double,4> &s,
                     long num_funcs, long curl_power,
                     const nym::Vector<nym::Vector<double,3>,4> &b,
                     std::vector<nym::Vector<double,3> > &value_funcs);

void scal_func_point(nym::Vector<double,4> &s, long num_funcs, std::vector<double> &value_funcs);

void face_func_point(long local_face, nym::Vector<double,4> &s,
                     long num_funcs, const nym::Vector<nym::Vector<double,3>,4> &grads,
                     std::vector<nym::Vector<double,3> > &value_funcs, std::vector<double> &value_div,
                     nym::Vector<double,3> &normal, std::vector<bool> &g);

void face_func_point(long opt, long local_face, nym::Vector<double,4> &s,
                     long num_funcs, const nym::Vector<nym::Vector<double,3>,4> &grads,
                     std::vector<nym::Vector<double,3> > &value_funcs, std::vector<double> &value_div,
                     nym::Vector<double,3> &normal);

void face_n_dot_func_point(long local_face, nym::Vector<double,4> &s,
                           long num_funcs, const nym::Vector<nym::Vector<double,3>,4> &grads,
                           std::vector<double> &value_ndotN, nym::Vector<double,3> &normal);

#endif
