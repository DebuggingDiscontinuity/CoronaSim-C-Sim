// updated
// update 6/01/2014
// TinyVector<T,N> class
#pragma once
#ifndef __TINYVEC__
#define __TINYVEC__
#include <limits>        // for INT_MIN
//#include <limits.h>    // for INT_MIN
#include <iostream>
#include <iomanip>       // setw()
#include <cmath>
#include <complex>
#include <stddef.h>

namespace nym {

#define _PROMOTE(A,B) typename promote_trait<A,B>::T_promote

template<class _Myt>
struct precision_trait {
  static const size_t precisionRank = 0;
  static const bool knowPrecisionRank = false;
};

#define DECLARE_PRECISION(_Myt,rank)              \
template<>                                        \
  struct precision_trait<_Myt> {                  \
  static const size_t precisionRank = rank;       \
  static const bool knowPrecisionRank = true;     \
};


DECLARE_PRECISION(size_t,50)
DECLARE_PRECISION(ptrdiff_t,100)
DECLARE_PRECISION(float,500)
DECLARE_PRECISION(double,600)
DECLARE_PRECISION(std::complex<float>,800)
DECLARE_PRECISION(std::complex<double>,900)

template<class T1, class T2, bool promoteToT1>
struct promote {
  typedef T1 T_promote;
};

template<class T1, class T2>
struct promote<T1,T2,false> {
  typedef T2 T_promote;
};

template<class T1, class T2>
struct promote_trait {
  // True if T1 is higher ranked
  static const bool T1IsBetter =
    precision_trait<T1>::precisionRank >
    precision_trait<T2>::precisionRank;

  // True if we know ranks for both T1 and T2
  static const bool knowBothRanks =
    precision_trait<T1>::knowPrecisionRank &&
    precision_trait<T2>::knowPrecisionRank;

  // True if we know T1 but not T2
  static const bool knowT1butNotT2 =
    precision_trait<T1>::knowPrecisionRank &&
    !precision_trait<T2>::knowPrecisionRank;

  // True if we know T2 but not T1
  static const bool knowT2butNotT1 =
    precision_trait<T2>::knowPrecisionRank &&
    !precision_trait<T1>::knowPrecisionRank;

  // True if T1 is bigger than T2
  static const bool T1IsLarger = sizeof(T1) >= sizeof(T2);

  // If we have both ranks, then use them.
  // If we have only one rank, then use the unknown type.
  // If we have neither rank, then promote to the larger type.
  static const bool promoteToT1 = knowBothRanks ? T1IsBetter : (knowT1butNotT2 ? false :
                                  (knowT2butNotT1 ? true : T1IsLarger));

  typedef typename promote<T1,T2,promoteToT1>::T_promote T_promote;
};

// Null Operand
struct nilOp {};

template<class T>
inline T operator+(const T& a, nilOp) { return a; }
template<class T>
inline T operator*(const T& a, nilOp) { return a; }

#define UPDATER(name,op)                             \
template<class X, class Y>                         \
  struct name {                                      \
  static inline void update(X& x, Y y) { x op y; } \
}

UPDATER(_plus_update,     +=);
UPDATER(_minus_update,    -=);
UPDATER(_multiply_update, *=);
UPDATER(_divide_update,   /=);

template<class X, class Y>
struct _update {
  static inline void update(X& x, Y y) { x = (X)y; }
};

// Binary operators that return type based on type promotion
#define BINARY_OP(name,op)                                       \
template<class T1, class T2>                                   \
  struct name {                                                  \
  typedef _PROMOTE(T1,T2) T_numtype;                           \
  static inline T_numtype apply(T1 a, T2 b) { return a op b; } \
};

BINARY_OP(Add,+)
BINARY_OP(Subtract,-)
BINARY_OP(Multiply,*)
BINARY_OP(Divide,/)

template<size_t N, size_t I>
struct metaVecAssign {
  static const size_t loopFlag = (I < N-1) ? 1 : 0;

  template<class T_vector, class T_expr, class T_updater>
  static void assign(T_vector& vec, T_expr expr, T_updater u) {
    u.update(vec(I), expr.access(I));
    metaVecAssign<N*loopFlag, (I+1)*loopFlag>::assign(vec,expr,u);
  }
};

template<>
struct metaVecAssign<0,0> {
  template<class T_vector, class T_expr, class T_updater>
  static void assign(T_vector&, T_expr, T_updater) { }
};

template<class T1, class T2>
struct _Min {
  typedef _PROMOTE(T1,T2) T_numtype;
  static inline T_numtype apply(T1 x, T2 y) { return (x < y ? x : y); }
};

template<class T1, class T2>
struct _Max {
  typedef _PROMOTE(T1,T2) T_numtype;
  static inline T_numtype apply(T1 x, T2 y) { return (x > y ? x : y); }
};

// Unary functions that return same type as argument
#define UNARY_FUNC(name,fun)                              \
template<class T>                                       \
  struct name {                                           \
  typedef T T_numtype;                                  \
  static inline T_numtype apply(T a) { return fun(a); } \
};

UNARY_FUNC(Fn_abs,std::abs)
UNARY_FUNC(Fn_acos,std::acos)
UNARY_FUNC(Fn_asin,std::asin)
UNARY_FUNC(Fn_atan,std::atan)
UNARY_FUNC(Fn_ceil,std::ceil)
UNARY_FUNC(Fn_cos,std::cos)
UNARY_FUNC(Fn_cosh,std::cosh)
UNARY_FUNC(Fn_exp,std::exp)
UNARY_FUNC(Fn_fabs,std::fabs)
UNARY_FUNC(Fn_floor,std::floor)
UNARY_FUNC(Fn_log,std::log)
UNARY_FUNC(Fn_log10,std::log10)
UNARY_FUNC(Fn_sin,std::sin)
UNARY_FUNC(Fn_sinh,std::sinh)
UNARY_FUNC(Fn_sqrt,std::sqrt)
UNARY_FUNC(Fn_tan,std::tan)
UNARY_FUNC(Fn_tanh,std::tanh)
UNARY_FUNC(Fn_conj,std::conj)
UNARY_FUNC(UnaryPlus,+)
UNARY_FUNC(UnaryMinus,-)

template<class _Myt>
struct _negate {
  typedef _Myt T_numtype;  // how about size_t?
  static inline T_numtype apply(_Myt x) { return -x; }
};

template<class T_expr>
class vecExpr {
public:
  typedef typename T_expr::T_numtype T_numtype;

  vecExpr(T_expr a)
    : iter_(a)
  { }

  vecExpr(const vecExpr<T_expr>& a)
    : iter_(a.iter_)
  { }

  size_t suggestLength() const { return iter_.suggestLength(); }
  T_numtype access(size_t i) const { return iter_.access(i); }
private:
  vecExpr();
  T_expr iter_;
};

class Range
{
public:
  Range()
    : _first(0), _last(0)
  { }

  Range(size_t first, size_t last)
    : _first(first), _last(last)
  { }

  size_t first(size_t lowRange = 0) const {
    if ( _first == 0 ) return lowRange;
    return _first;
  }

  size_t last(size_t highRange = 0) const {
    if ( _last == 0 ) return highRange;
    return _last;
  }

  static Range all() { return Range(0,0); }
private:
  size_t _first;
  size_t _last;
};

/*
 * Initialization lists provide a convenient way to set the elements
 * of an array.  For example,
 *
 * Array<ptrdiff_t,2> A(3,3);
 * A = 1, 0, 0,
 *     0, 1, 0,
 *     0, 0, 1;
 */
template<class T1, class T2>
class ListInitializer {
public:
  ListInitializer(T2 iter)
    : iter_(iter)
  {  }

  ListInitializer<T1,T2> operator,(T1 x) {
    *iter_ = x;
    return ListInitializer<T1,T2>(iter_ + 1);
  }
protected:
  T2 iter_;
};

template<class T_array, class T_iterator = class T_array::T_numtype*>
class ListInitializationSwitch {
public:
  typedef typename T_array::T_numtype T_numtype;

  ListInitializationSwitch(T_array& array, T_numtype value)
    : array_(array), value_(value), wipeOnDestruct_(true)
  { }

  ~ListInitializationSwitch() {
    if (wipeOnDestruct_) array_.initialize(value_);
  }

  ListInitializer<T_numtype,T_iterator> operator,(T_numtype x) {
    wipeOnDestruct_ = false;
    T_iterator iter = array_.getInitializationIterator();
    *iter = value_;
    T_iterator iter2 = iter + 1;
    *iter2 = x;
    return ListInitializer<T_numtype, T_iterator>(iter2 + 1);
  }
protected:
  T_array& array_;
  T_numtype value_;
  mutable bool wipeOnDestruct_;
};

template<class _Myt, ptrdiff_t N>
class TinyVectorIterConst;

template<class _Myt>
class vecExprConst {
public:
  typedef _Myt T_numtype;

  vecExprConst(_Myt value)
    : _Val(value)
  { }

  size_t suggestLength() const   { return 0; }
  T_numtype access(size_t) const   { return _Val; }
private:
  vecExprConst() { }
  T_numtype _Val;
};

template<class _Myt, ptrdiff_t N>
class Array;

template<class _Myt, ptrdiff_t N>
class Vector {
public:
  typedef _Myt                           T_numtype;
  typedef Vector<_Myt,N>                 T_vector;
  typedef TinyVectorIterConst<_Myt,N>    T_constIterator;

  Vector()  { }
  ~Vector() { }

  Vector(const T_vector& x) {
    for (size_t i=0; i<N; ++i) data_[i] = x.data_[i];
  }

  template <class T2>
  Vector(const Vector<T2,N>& x) {
    for (size_t i=0; i<N; ++i) data_[i] = static_cast<_Myt>(x(i));
  }

  Vector(const _Myt initValue) {
    for (size_t i=0; i<N; ++i) data_[i] = initValue;
  }

  Vector(const _Myt x[]) { memcpy(data_,x,N*sizeof(_Myt)); }

  template<class P_expr>
  Vector(vecExpr<P_expr> expr) {
    assign(expr, _update<_Myt, typename P_expr::T_numtype>());
  }

  template <class T2>
  Vector(const Array<T2,1> & x) {
    assert( x.size() == N );
    for (size_t i=0; i<N; ++i) data_[i] = x(i);
  }

  // user can add constructors according to their needs
  Vector(_Myt x0, _Myt x1){
    data_[0] = x0;
    data_[1] = x1;
  }

  Vector(_Myt x0, _Myt x1, _Myt x2){
    data_[0] = x0;
    data_[1] = x1;
    data_[2] = x2;
  }

  Vector(_Myt x0, _Myt x1, _Myt x2, _Myt x3) {
    data_[0] = x0;
    data_[1] = x1;
    data_[2] = x2;
    data_[3] = x3;
  }

  T_constIterator beginFast() const { return T_constIterator(*this); }
  _Myt*       begin()       { return data_; }
  const _Myt* begin() const { return data_; }
  _Myt*       end()       { return data_ + N; }
  const _Myt* end() const { return data_ + N; }

  _Myt * data() { return data_; }
  const _Myt * data() const { return data_; }
  size_t suggestLength() const { return N; }
  size_t size() const { return N; } // kdz, Nov-18-2014
  _Myt& access(size_t i) { return data_[i]; }
  _Myt access(size_t i) const { return data_[i]; }

  template<class P_expr, class P_updater>
  void assign(P_expr expr, P_updater up) {
    metaVecAssign<N, 0>::assign(*this, expr, up);
  }

  // Subscripting operators
  const _Myt& operator()(size_t i) const { return data_[i]; }
  _Myt& operator()(size_t i) { return data_[i]; }
  const _Myt& operator[](size_t i) const { return data_[i]; }
  _Myt& operator[](size_t i) { return data_[i]; }

  // Assignment operators
  ListInitializationSwitch<T_vector,_Myt*> operator=(_Myt x) {
    return ListInitializationSwitch<T_vector,_Myt*>(*this, x);
  }

  T_vector& initialize(const _Myt x) {
    typedef vecExprConst<_Myt> T_expr;
    (*this) = vecExpr<T_expr>(T_expr(x));
    return *this;
  }
#define SCALAR_OP(op) \
    T_vector& operator op (const _Myt x) {   \
    typedef vecExprConst<_Myt> T_expr;     \
    (*this) op vecExpr<T_expr>(T_expr(x)); \
    return *this;                          \
  }
  SCALAR_OP(+=)
  SCALAR_OP(-=)
  SCALAR_OP(*=)
  SCALAR_OP(/=)

  // Assignment operators with TinyVector operand
#define TINYVECTOR_OP(op)  \
  template<class P_numtype2>   \
    T_vector& operator op (const Vector<P_numtype2, N> & x) {  \
    (*this) op vecExpr<typename Vector<P_numtype2, N>::T_constIterator>(x.beginFast());  \
    return *this;  \
  }

  TINYVECTOR_OP(=)
  TINYVECTOR_OP(-=)
  TINYVECTOR_OP(+=)
  TINYVECTOR_OP(*=)
  TINYVECTOR_OP(/=)

  // Vector expression operand
#define TINYVECTOR_VECTOR_OP(op, name) \
    template<class P_expr> T_vector& operator op (vecExpr<P_expr> expr) { \
    assign(expr, name<T_numtype, typename P_expr::T_numtype>());    \
    return *this;                                                       \
  }

  TINYVECTOR_VECTOR_OP(=,_update)
  TINYVECTOR_VECTOR_OP(+=, _plus_update)
  TINYVECTOR_VECTOR_OP(-=, _minus_update)
  TINYVECTOR_VECTOR_OP(*=,_multiply_update)
  TINYVECTOR_VECTOR_OP(/=,_divide_update)

  _Myt* getInitializationIterator() { return data_; }
private:
  _Myt data_[N];
};

template<class T, ptrdiff_t N> // ptrdiff_t
std::ostream& operator<<(std::ostream& os, const Vector<T,N>& x) {
  os << " [ ";
  for (size_t i=0; i < N; ++i) {
    os << std::setw(9) << x(i) << " ";
    if (!((i+1)%7))
      os << std::endl << "  ";
  }
  os << " ]";
  return os;
}

template<class _Myt>
class Vector<_Myt,0> {};

template<class T, ptrdiff_t N>
class TinyVectorIterConst {
public:
  typedef T T_numtype;
  explicit TinyVectorIterConst(const Vector<T,N>& x)
    : data_(x.data())
  { }

  T access(size_t i) const  { return data_[i]; }
  size_t suggestLength() const  { return N; }
private:
  const T * data_;
};

template<class P_expr1, class P_expr2, class P_op>
class vecExprOp {
public:
  typedef _PROMOTE(typename P_expr1::T_numtype, typename P_expr2::T_numtype) T_numtype;

  vecExprOp(P_expr1 a, P_expr2 b)
    : iter1_(a), iter2_(b)
  { }

  size_t suggestLength() const   {
    size_t length1 = iter1_.suggestLength();
    if (length1 != 0) return length1;
    return iter2_.suggestLength();
  }

  T_numtype access(size_t i) const   {
    return P_op::apply(iter1_.access(i), iter2_.access(i));
  }
private:
  vecExprOp();
  P_expr1 iter1_;
  P_expr2 iter2_;
};

template<class P_expr, class P_op>
class vecExprUnaryOp {
public:
  typedef typename P_op::T_numtype T_numtype;

  vecExprUnaryOp(P_expr iter)
    : iter_(iter)
  { }

  size_t suggestLength() const { return iter_.suggestLength(); }
  T_numtype access(size_t i) const    { return P_op::apply(iter_.access(i)); }
private:
  vecExprUnaryOp() { }
  P_expr iter_;
};



// Some miscellaneous operators that don't seem to belong anywhere else.
template<class P_expr>
inline vecExpr<vecExprUnaryOp<vecExpr<P_expr>, _negate<typename P_expr::T_numtype> > >
operator-(vecExpr<P_expr> a) {
  typedef vecExprUnaryOp<vecExpr<P_expr>, _negate<typename P_expr::T_numtype> > T_expr;
  return vecExpr<T_expr>(T_expr(a));
}

template<class _Myt, ptrdiff_t N>
inline vecExpr<vecExprUnaryOp<TinyVectorIterConst<_Myt,N>, _negate<_Myt> > >
operator-(const Vector<_Myt,N>& a) {
  typedef vecExprUnaryOp<TinyVectorIterConst<_Myt,N>, _negate<_Myt> > T_expr;
  return vecExpr<T_expr>(T_expr(a.beginFast()));
}

template<size_t N, size_t I>
struct metaVectorDot {
  static const size_t loopFlag = (I < N-1) ? 1 : 0;

  template<class T_expr1, class T_expr2>
  static inline _PROMOTE(typename T_expr1::T_numtype,typename T_expr2::T_numtype)
  f(const T_expr1& a, const T_expr2& b) {
    return a.access(I) * b.access(I) + metaVectorDot<loopFlag * N, loopFlag * (I+1)>::f(a,b);
  }

  template<class T_expr1, class T_expr2>
  static inline _PROMOTE(typename T_expr1::T_numtype,typename T_expr2::T_numtype)
  f_value_ref(T_expr1 a, const T_expr2& b) {
    return a.access(I) * b.access(I) + metaVectorDot<loopFlag * N, loopFlag * (I+1)>::f(a,b);
  }

  template<class T_expr1, class T_expr2>
  static inline _PROMOTE(typename T_expr1::T_numtype,typename T_expr2::T_numtype)
  f_ref_value(const T_expr1& a, T_expr2 b) {
    return a.access(I) * b.access(I) + metaVectorDot<loopFlag * N, loopFlag * (I+1)>::f(a,b);
  }
};

template<>
struct metaVectorDot<0,0> {
  template<class T_expr1, class T_expr2>
  static inline nilOp f(const T_expr1&, const T_expr2&) { return nilOp(); }
};

#define META_VECTOR_OP(name, op) \
template<size_t N, size_t I>                                                      \
  struct name {                                                                     \
  static const size_t loopFlag = (I < N-1) ? 1 : 0;                             \
  template<class T_expr1>                                                    \
  static inline typename T_expr1::T_numtype                                     \
    f(const T_expr1& a) {                                                         \
    return a(I) op name<loopFlag*N, loopFlag*(I+1)>::f(a);                    \
  }                                                                             \
};                                                                                \
template<>                                                                        \
  struct name<0,0> {                                                                \
  template<class T_expr1>                                                    \
  static inline nilOp f(const T_expr1&) { return nilOp(); }                     \
};

META_VECTOR_OP(metaVectorSum,+)
META_VECTOR_OP(metaVectorProduct,*)

template<class T, ptrdiff_t N>
inline T product(const Vector<T,N>& a) {
  return metaVectorProduct<N,0>::f(a);
}

template<class T, ptrdiff_t N> // kdz, Jan-13-2014, change to ptrdiff_t
inline T sum(const Vector<T,N>& a) {
  return metaVectorSum<N,0>::f(a);
}

template<class T1, class T2, ptrdiff_t N>
inline _PROMOTE(T1,T2)
dot(const Vector<T1,N>& a, const Vector<T2,N>& b) {
  return metaVectorDot<N,0>::f(a,b);
}

template<class T_expr1, class T2, ptrdiff_t N>
inline _PROMOTE(typename T_expr1::T_numtype, T2)
dot(vecExpr<T_expr1> a, const Vector<T2, N>& b) {
  return metaVectorDot<N, 0>::f_value_ref(a,b);
}

template<class T1, class T_expr2, ptrdiff_t N>
inline _PROMOTE(T1, typename T_expr2::T_numtype)
dot(const Vector<T1, N>& a, vecExpr<T_expr2> b) {
  return metaVectorDot<N, 0>::f_ref_value(a,b);
}

// cross product
template<class T1, class T2>
inline Vector<_PROMOTE(T1,T2),3>
cross(const Vector<T1,3>& x, const Vector<T2,3>& y) {
  return Vector<_PROMOTE(T1,T2),3>(x(1)*y(2) - y(1)*x(2),
                                   y(0)*x(2) - x(0)*y(2), x(0)*y(1) - y(0)*x(1));
}


// kdz, 6/01/2014
template<class T1, class T_expr2>
inline Vector<_PROMOTE(T1, typename T_expr2::T_numtype),3>
cross(const Vector<T1, 3>& x, vecExpr<T_expr2> y) { // length of y should be 3
  return Vector<_PROMOTE(T1, typename T_expr2::T_numtype), 3>(x(1)*y.access(2) - y.access(1)*x(2),
         y.access(0)*x(2) - x(0)*y.access(2), x(0)*y.access(1) - y.access(0)*x(1));
}

// kdz, 9/16/2014
template<class T_expr1, class T_expr2>
inline Vector<_PROMOTE(typename T_expr1::T_numtype, typename T_expr2::T_numtype), 3>
cross(vecExpr<T_expr1> x, vecExpr<T_expr2> y) { // length of x,y should be 3
  return Vector<_PROMOTE(typename T_expr1::T_numtype, typename T_expr2::T_numtype), 3>(x.access(1)*y.access(2) - y.access(1)*x.access(2),
         y.access(0)*x.access(2) - x.access(0)*y.access(2), x.access(0)*y.access(1) - y.access(0)*x.access(1));
}

// kdz, 9/16/2014
template<class T_expr1, class T2>
inline Vector<_PROMOTE(typename T_expr1::T_numtype, T2), 3>
cross(vecExpr<T_expr1> x, const Vector<T2, 3>& y ) { // length of x should be 3
  return Vector<_PROMOTE(typename T_expr1::T_numtype, T2), 3>(x.access(1)*y(2) - y(1)*x.access(2),
         y(0)*x.access(2) - x.access(0)*y(2), x.access(0)*y(1) - y(0)*x.access(1));
}

// sum(expr)
// we do not use type_promote
template<typename P_expr>
inline typename P_expr::T_numtype
sum(vecExpr<P_expr> expr) {
  typedef typename P_expr::T_numtype T_numtype;
  typedef T_numtype      T_sumtype;

  T_sumtype sum = 0;
  size_t length = expr.suggestLength();
  for (size_t i=0; i<length; ++i) sum += expr.access(i);
  return sum;
}

// dot(expr,expr)
template<typename P_expr1, typename P_expr2>
inline _PROMOTE(typename P_expr1::T_numtype, typename P_expr2::T_numtype)
dot(vecExpr<P_expr1> expr1, vecExpr<P_expr2> expr2) {
  typedef _PROMOTE(typename P_expr1::T_numtype, typename P_expr2::T_numtype) T_sumtype;

  T_sumtype sum = 0;
  size_t length = expr1.suggestLength();
  for (size_t i=0; i<length; ++i) sum += expr1.access(i) * expr2.access(i);
  return sum;
}

// Expression templates for vectors, unary functions
#define EXPR_UNARY_TINYARRAY_OP(fun, functor)                                                    \
template<class P_expr1>                                                                                  \
inline vecExpr<vecExprUnaryOp<vecExpr<P_expr1>, functor<typename P_expr1::T_numtype> > >         \
  fun(vecExpr<P_expr1> d1) {                                                                               \
  typedef vecExprUnaryOp<vecExpr<P_expr1>, functor<typename P_expr1::T_numtype> > T_expr;      \
  return vecExpr<T_expr>(T_expr(d1));                                                             \
}                                                                                                      \
template<class P1, ptrdiff_t N1>                                                                     \
inline vecExpr<vecExprUnaryOp<TinyVectorIterConst<P1,N1>, functor<P1> > >     \
  fun(const Vector<P1,N1>& d1) {                                                             \
  typedef vecExprUnaryOp<TinyVectorIterConst<P1,N1>, functor<P1> > T_expr;  \
  return vecExpr<T_expr>(T_expr(d1.beginFast()));                                                   \
}

EXPR_UNARY_TINYARRAY_OP(abs, Fn_abs)
EXPR_UNARY_TINYARRAY_OP(conj, Fn_conj)
EXPR_UNARY_TINYARRAY_OP(floor, Fn_floor)

// vecExpr<P_expr1> op vecExpr<P_expr2>
// vecExpr<P_expr1> op Vector<P2,N2>
// vecExpr<P_expr1> op T
// Vector<P1,N1> op vecExpr<P_expr2>
// Vector<P1,N1> op Vector<P2,N2>
// Vector<P1,N1> op T
// T op vecExpr<P_expr2>
// T op Vector<P2,N2>
#define EXPR_OP(name, op) \
template<class P_expr1, class P_expr2> \
inline vecExpr<vecExprOp<vecExpr<P_expr1>, vecExpr<P_expr2>, name<typename P_expr1::T_numtype, typename P_expr2::T_numtype> > > \
  operator op (vecExpr<P_expr1> d1, vecExpr<P_expr2> d2) { \
  typedef vecExprOp<vecExpr<P_expr1>, vecExpr<P_expr2>, name<typename P_expr1::T_numtype, typename P_expr2::T_numtype> > T_expr; \
  return vecExpr<T_expr>(T_expr(d1, d2)); \
} \
template<class P_expr1, class P2, ptrdiff_t N2> \
inline vecExpr<vecExprOp<vecExpr<P_expr1>, TinyVectorIterConst<P2, N2>,name<typename P_expr1::T_numtype, P2 > > > \
  operator op (vecExpr<P_expr1> d1, const Vector<P2,N2>& d2) { \
  typedef vecExprOp<vecExpr<P_expr1>, TinyVectorIterConst<P2, N2>, name<typename P_expr1::T_numtype, P2> > T_expr; \
  return vecExpr<T_expr>(T_expr(d1, d2.beginFast())); \
} \
template<class P_expr1, class T> \
inline vecExpr<vecExprOp<vecExpr<P_expr1>, vecExprConst<T>, name<typename P_expr1::T_numtype, T> > > \
  operator op (vecExpr<P_expr1> d1, T d2) { \
  typedef vecExprOp<vecExpr<P_expr1>, vecExprConst<T>, name<typename P_expr1::T_numtype, T> > T_expr; \
  return vecExpr<T_expr>(T_expr(d1, vecExprConst<T>(d2))); \
} \
template<class P1, ptrdiff_t N1, class P_expr2> \
inline vecExpr<vecExprOp<TinyVectorIterConst<P1, N1>, vecExpr<P_expr2>, name<P1, typename P_expr2::T_numtype> > > \
  operator op (const Vector<P1, N1>& d1, vecExpr<P_expr2> d2) { \
  typedef vecExprOp<TinyVectorIterConst<P1, N1>, vecExpr<P_expr2>,name<P1, typename P_expr2::T_numtype> > T_expr; \
  return vecExpr<T_expr>(T_expr(d1.beginFast(), d2)); \
}\
template<class P1, ptrdiff_t N1, class P2, ptrdiff_t N2> \
inline vecExpr<vecExprOp<TinyVectorIterConst<P1,N1>,TinyVectorIterConst<P2,N2>,name<P1, P2> > > \
  operator op (const Vector<P1, N1>& d1, const Vector<P2, N2>& d2) { \
  typedef vecExprOp<TinyVectorIterConst<P1, N1>, TinyVectorIterConst<P2,N2>,name<P1, P2> > T_expr; \
  return vecExpr<T_expr>(T_expr(d1.beginFast(), d2.beginFast())); \
} \
template<class P1, ptrdiff_t N1, class T> \
inline vecExpr<vecExprOp<TinyVectorIterConst<P1, N1>, vecExprConst<T>, name<P1, T > > > \
  operator op (const Vector<P1, N1>& d1, T d2) { \
  typedef vecExprOp<TinyVectorIterConst<P1,N1>, vecExprConst<T>, name<P1, T> > T_expr; \
  return vecExpr<T_expr>(T_expr(d1.beginFast(), vecExprConst<T>(d2))); \
} \
template<class P_expr2, class T> \
inline vecExpr<vecExprOp<vecExprConst<T>, vecExpr<P_expr2>, name<T, typename P_expr2::T_numtype > > > \
  operator op (T d1, vecExpr<P_expr2> d2) { \
  typedef vecExprOp<vecExprConst<T>, vecExpr<P_expr2>, name<T, typename P_expr2::T_numtype> > T_expr; \
  return vecExpr<T_expr>(T_expr(vecExprConst<T>(d1), d2)); \
} \
template<class P2, ptrdiff_t N2, class T> \
inline vecExpr<vecExprOp<vecExprConst<T>, TinyVectorIterConst<P2,N2>,name<T,P2> > > \
  operator op (T d1, const Vector<P2,N2>& d2) { \
  typedef vecExprOp<vecExprConst<T>, TinyVectorIterConst<P2,N2>, name<T,P2> > T_expr; \
  return vecExpr<T_expr>(T_expr(vecExprConst<T>(d1), d2.beginFast())); \
}

EXPR_OP(Add,+)
EXPR_OP(Subtract,-)
EXPR_OP(Multiply,*)
EXPR_OP(Divide,/)

} // end of namespace

#endif

