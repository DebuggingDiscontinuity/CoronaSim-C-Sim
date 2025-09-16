// updated
//
// Array<T,N>
// first index is 0
#pragma once
#ifndef __ARRAY__
#define __ARRAY__
#include <limits.h>
#include "tinyvec.h"
namespace nym {

// expression template base class
template<class _Myt>
struct et{
  _Myt& unwrap() { return static_cast<_Myt&>(*this); }
  const _Myt& unwrap() const { return static_cast<const _Myt&>(*this); }
};

template<class _Myt>
class MemoryBlockRef;

// Class MemoryBlock provides a reference-counted block of memory. The memory
// is automatically deallocated when the last referring object is destructed.
template<class _Myt>
class MemoryBlock {
protected:
  MemoryBlock() {
    _data = 0;
    ref_ = 0;
  }

  explicit MemoryBlock(size_t _Count) {
    _data = new _Myt[_Count];
    ref_ = 0;
  }

  ~MemoryBlock() { if(_data)  delete [] _data; }
  void           addRef() { ++ref_; }
  _Myt*             data() { return _data; }
  size_t         removeRef() { return --ref_; }
private:
  friend class MemoryBlockRef<_Myt>;
  _Myt *     _data;
  ptrdiff_t ref_;
};

template<class _Myt>
class NullMemoryBlock : public MemoryBlock<_Myt> {
public:
  NullMemoryBlock() {
    // This ensures that the delete operator will not be invoked
    // on an instance of NullMemoryBlock in removeReference().
    MemoryBlock<_Myt>::addRef();
  }

  ~NullMemoryBlock()  { }
};

template<class _Myt>
class MemoryBlockRef {
private:
  MemoryBlock<_Myt>* block_;
  static NullMemoryBlock<_Myt> nullBlock_;
  void operator=(const MemoryBlockRef<_Myt>&) { }
public:
  MemoryBlockRef() {
    block_ = &nullBlock_;
    block_->addRef();
    data_ = 0;
  }

  explicit MemoryBlockRef(size_t items) {
    block_ = new MemoryBlock<_Myt>(items);
    block_->addRef();
    data_ = block_->data();
  }

  void blockRemoveRef() {
    if ((block_->removeRef()==0) && (block_ != &nullBlock_)) delete block_;
  }
  ~MemoryBlockRef() { blockRemoveRef(); }
protected:
  _Myt * data_;
  void changeToNullBlock() {
    blockRemoveRef();
    block_ = &nullBlock_;
    block_->addRef();
    data_ = 0;
  }

  void changeBlock(MemoryBlockRef<_Myt>& ref) {
    blockRemoveRef();
    block_ = ref.block_;
    block_->addRef();
    data_ = ref.data_;
  }

  void newBlock(size_t items) {
    blockRemoveRef();
    block_ = new MemoryBlock<_Myt>(items);
    block_->addRef();
    data_ = block_->data();
  }
};

// Null memory block for each (template) instantiation of MemoryBlockReference
template<class _Myt>
NullMemoryBlock<_Myt> MemoryBlockRef<_Myt>::nullBlock_;

// my implementation of is_same
template <typename T, typename U>
struct is_same
{
  static const bool value = false;
};
template<typename T>
struct is_same<T,T> // specialization
{
  static const bool value = true;
};

// at least 1-D
template<class _Myt, class T1, class T2 = nilOp, class T3 = nilOp, class T4 = nilOp>
struct SliceInfo {
  typedef Array<_Myt,
      is_same<T1,Range>::value
    + is_same<T2,Range>::value
    + is_same<T3,Range>::value
    + is_same<T4,Range>::value> T_slice;
};
/*struct SliceInfo {
  typedef Array<_Myt,
      std::is_same<T1,Range>::value
    + std::is_same<T2,Range>::value
    + std::is_same<T3,Range>::value
    + std::is_same<T4,Range>::value> T_slice;
};
*/

template<class _Myt, ptrdiff_t _Rank>
class ArrayIter;

template<class _Myt>
class ArrayExpr;

template<class _Myt>
class ArrayExprConstant {
public:
  typedef _Myt T_numtype;
  static const size_t rank = 0;

  ArrayExprConstant(_Myt value)
    : value_(value)
  { }

  size_t ordering(ptrdiff_t)   { return INT_MIN; }
  size_t lbound(ptrdiff_t)    { return INT_MIN; }
  size_t ubound(ptrdiff_t)    { return INT_MAX; }

  template<ptrdiff_t _Rank>
  _Myt operator()(const Vector<ptrdiff_t,_Rank>&) { return value_; }
protected:
  _Myt value_;
};

//  Default to scalar.
template <class T>
struct asExpr {
  typedef ArrayExprConstant<T> T_expr;
  static T_expr getExpr(const T& x) { return T_expr(x); }
};

//  Already an expression template term
template <class T>
struct asExpr<ArrayExpr<T> > {
  typedef ArrayExpr<T> T_expr;
  static const T_expr& getExpr(const T_expr& x) { return x; }
};

//  An array operand
template <class T,ptrdiff_t _Rank>
struct asExpr<Array<T,_Rank> > {
  typedef ArrayIter<T,_Rank> T_expr;
  static T_expr getExpr(const Array<T,_Rank>& x) { return x.beginFast(); }
};

template<class _Myt, ptrdiff_t _Rank>
class Array
  : public MemoryBlockRef<_Myt>, public et<Array<_Myt,_Rank> >
{
private:

  typedef MemoryBlockRef<_Myt> T_base;
  using T_base::data_;
  using T_base::changeToNullBlock; // my add for linux

public:
  typedef _Myt                    T_numtype;
  typedef Array<_Myt,_Rank>       T_array;
  typedef ArrayIter<_Myt,_Rank>   T_iterator;
  typedef _Myt                    value_type;

  // Construct an array from an array expression.
  template<class T_expr>
  explicit Array(ArrayExpr<T_expr> expr);

  Array(void) {
    length_ = 0;
    stride_ = 0;
  }

  explicit Array(size_t _Ax0) {
    length_(0) = _Ax0;
    setupStorage();
  }

  Array(size_t _Ax0, size_t _Ax1) {
    //assert(_Ax0>=0&&_Ax1>=0);
    length_(0) = _Ax0;
    length_(1) = _Ax1;
    setupStorage();
  }

  Array(size_t _Ax0, size_t _Ax1, size_t _Ax2) {
    length_(0) = _Ax0;
    length_(1) = _Ax1;
    length_(2) = _Ax2;
    setupStorage();
  }

  Array(size_t _Ax0, size_t _Ax1, size_t _Ax2, size_t _Ax3) {
    length_(0) = _Ax0;
    length_(1) = _Ax1;
    length_(2) = _Ax2;
    length_(3) = _Ax3;
    setupStorage();
  }

  // This constructor takes an extent (length) vector and storage format.
  Array(const Vector<size_t,_Rank>& extent) {
    length_ = extent;
    setupStorage();
  }

  // Create a reference of another array
  Array(const T_array& array) {
    reference(const_cast<T_array&>(array));
  }

  /*
  * These constructors make the array a view of a subportion of another
  * array.  If there fewer than N_rank Range arguments provided, no
  * slicing is performed in the unspecified ranks.
  * e.g. Array<ptrdiff_t,3> A(20,20,20);
  *      Array<ptrdiff_t,3> B(A, Range(5,15));
  * is equivalent to:
  *      Array<ptrdiff_t,3> B(A, Range(5,15), Range::all(), Range::all());
  */
  Array(T_array& array, Range r0) {
    reference(array);
    slice(0, r0);
  }

  Array(T_array& array, Range r0, Range r1) {
    reference(array);
    slice(0, r0);
    slice(1, r1);
  }

  Array(T_array& array, Range r0, Range r1, Range r2) {
    reference(array);
    slice(0, r0);
    slice(1, r1);
    slice(2, r2);
  }

  Array(T_array& array, Range r0, Range r1, Range r2, Range r3) {
    reference(array);
    slice(0, r0);
    slice(1, r1);
    slice(2, r2);
    slice(3, r3);
  }

  /*
  * This constructor is invoked by the operator()'s which take
  * a combination of integer and Range arguments.  It's not intended
  * for end-user use.
  */
  template<ptrdiff_t N2, class R0, class R1, class R2, class R3>
  Array(Array<_Myt,N2>& array, R0 r0, R1 r1, R2 r2, R3 r3) {
    constructSlice(array, r0, r1, r2, r3);
  }

  // Member functions
  T_iterator                           beginFast() const { return T_iterator(*this); }
  const _Myt*                          data() const { return data_; }
  _Myt*                                data() { return data_; }
  const _Myt*                          begin() const { return data_; }
  _Myt*                                begin() { return data_; }
  const _Myt*                          end() const { return data_+size(); }
  _Myt*                                end() { return data_+size(); }
  ptrdiff_t                            extent(ptrdiff_t rank) const { return length_(rank); }
  const Vector<ptrdiff_t,_Rank>&   extent() const { return length_; }
  void                                 free() { changeToNullBlock(); length_ = 0; }
  size_t                               size()           const { return product(length_); }
  const Vector<ptrdiff_t,_Rank>&   stride()         const { return stride_; }
  ptrdiff_t                            stride(ptrdiff_t rank) const { return stride_(rank); }
  ptrdiff_t                            ubound(ptrdiff_t rank) const { return length_(rank) - 1; }
  Vector<ptrdiff_t,_Rank>          ubound() const { return length_-1; }
  ptrdiff_t                            ordering(ptrdiff_t index) const { return _Rank - 1 - index; }
  void                                 slice(ptrdiff_t rank, Range r);
  void                                 reference(const T_array&);

  void resize(size_t _Ax0) {
    //assert(_Ax0>0 && _Rank==1);
    if (_Ax0 != length_(0)) {
      length_(0) = _Ax0;
      setupStorage();
    }
  }

  void resize(size_t _Ax0, size_t _Ax1) {
    //cout << _Ax0 << "\t" << _Ax1 << "\t" << N_rank << endl;
    //assert(_Ax0>0 && _Ax1>0 && _Rank==2);
    if (_Ax0!=length_(0) || _Ax1!=length_(1)) {
      length_(0) = _Ax0;
      length_(1) = _Ax1;
      setupStorage();
    }
  }

  void resize(size_t _Ax0, size_t _Ax1, size_t _Ax2) {
    //assert(_Ax0>0 && _Ax1>0 && _Ax2>0 && _Rank==3);
    if (_Ax0!=length_(0) || _Ax1!=length_(1) || _Ax2!=length_(2)) {
      length_(0) = _Ax0;
      length_(1) = _Ax1;
      length_(2) = _Ax2;
      setupStorage();
    }
  }

  void resize(size_t _Ax0, size_t _Ax1, size_t _Ax2, size_t _Ax3) {
    //assert(_Ax0>0 && _Ax1>0 && _Ax2>0 && _Ax3>0 && _Rank==4);
    if (_Ax0!=length_(0) || _Ax1!= length_(1) || _Ax2!=length_(2) || _Ax3!=length_(3)) {
      length_(0) = _Ax0;
      length_(1) = _Ax1;
      length_(2) = _Ax2;
      length_(3) = _Ax3;
      setupStorage();
    }
  }

  void resize(const Vector<ptrdiff_t,_Rank>& _Ax) {
    length_ = _Ax;
    setupStorage();
  }

  template<ptrdiff_t N2>
  const _Myt& operator()(const Vector<ptrdiff_t,N2>& index) const {
    return data_[dot(index, stride_)];
  }

  template<ptrdiff_t N2>
  _Myt& operator()(const Vector<ptrdiff_t,N2>& index) {
    return data_[dot(index, stride_)];
  }

  const _Myt& operator()(ptrdiff_t i0) const {
    return data_[i0 * stride_(0)];
  }

  _Myt& operator()(ptrdiff_t i0) {
    return data_[i0 * stride_(0)];
  }

  const _Myt& operator()(ptrdiff_t i0, ptrdiff_t i1) const {
    return data_[i0*stride_(0) + i1*stride_(1)];
  }

  _Myt& operator()(ptrdiff_t i0, ptrdiff_t i1) {
    return data_[i0*stride_(0) + i1*stride_(1)];
  }

  const _Myt& operator()(ptrdiff_t i0, ptrdiff_t i1, ptrdiff_t i2) const {
    return data_[i0*stride_(0) + i1*stride_(1) + i2*stride_(2)];
  }

  _Myt& operator()(ptrdiff_t i0, ptrdiff_t i1, ptrdiff_t i2) {
    return data_[i0*stride_(0) + i1*stride_(1) + i2*stride_(2)];
  }

  const _Myt& operator()(ptrdiff_t i0, ptrdiff_t i1, ptrdiff_t i2, ptrdiff_t i3) const {
    return data_[i0*stride_(0) + i1*stride_(1) + i2*stride_(2) + i3*stride_(3)];
  }

  _Myt& operator()(ptrdiff_t i0, ptrdiff_t i1, ptrdiff_t i2, ptrdiff_t i3) {
    return data_[i0*stride_(0) + i1*stride_(1) + i2*stride_(2) + i3*stride_(3)];
  }

  /// for size_t
  const _Myt& operator()(size_t i0) const {
    return data_[i0 * stride_(0)];
  }

  _Myt& operator()(size_t i0) {
    return data_[i0 * stride_(0)];
  }

  const _Myt& operator()(size_t i0, size_t i1) const {
    return data_[i0*stride_(0) + i1*stride_(1)];
  }

  _Myt& operator()(size_t i0, size_t i1) {
    return data_[i0*stride_(0) + i1*stride_(1)];
  }

  const _Myt& operator()(size_t i0, size_t i1, size_t i2) const {
    return data_[i0*stride_(0) + i1*stride_(1) + i2*stride_(2)];
  }

  _Myt& operator()(size_t i0, size_t i1, size_t i2) {
    return data_[i0*stride_(0) + i1*stride_(1) + i2*stride_(2)];
  }

  const _Myt& operator()(size_t i0, size_t i1, size_t i2, size_t i3) const {
    return data_[i0*stride_(0) + i1*stride_(1) + i2*stride_(2) + i3*stride_(3)];
  }

  _Myt& operator()(size_t i0, size_t i1, size_t i2, size_t i3) {
    return data_[i0*stride_(0) + i1*stride_(1) + i2*stride_(2) + i3*stride_(3)];
  }


  T_array& noConst() const { return const_cast<T_array&>(*this); }

  // Allow any mixture of Range, ptrdiff_t as
  // operands for operator():   A(Range(3,7), 5, Range(2,4))
  /*
  * These versions of operator() allow any combination of ptrdiff_t
  * and Range operands to be used.  Each ptrdiff_t operand reduces
  * the rank of the resulting array by one.
  *
  * e.g.  Array<ptrdiff_t,4> A(20,20,20,20);
  *       Array<ptrdiff_t,2> B = A(Range(5,15), 3, 5, Range(8,9));
  *
  * SliceInfo is a helper class.
  * It counts the number of Range vs. ptrdiff_t arguments
  *
  * This operator() is not provided with a single argument because
  * the appropriate cases exist above.
  */
  template<class T1>
  typename SliceInfo<_Myt,T1>::T_slice operator()(T1 r1) const {
    typedef typename SliceInfo<_Myt,T1>::T_slice slice;
    return slice(noConst(), r1, nilOp(), nilOp(), nilOp());
  }

  template<class T1, class T2>
  typename SliceInfo<_Myt,T1,T2>::T_slice operator()(T1 r1, T2 r2) const {
    typedef typename SliceInfo<_Myt,T1,T2>::T_slice slice;
    return slice(noConst(), r1, r2, nilOp(), nilOp());
  }

  template<class T1, class T2, class T3>
  typename SliceInfo<_Myt,T1,T2,T3>::T_slice operator()(T1 r1, T2 r2, T3 r3) const {
    typedef typename SliceInfo<_Myt,T1,T2,T3>::T_slice slice;
    return slice(noConst(), r1, r2, r3, nilOp());
  }

  template<class T1, class T2, class T3, class T4>
  typename SliceInfo<_Myt,T1,T2,T3,T4>::T_slice operator()(T1 r1, T2 r2, T3 r3, T4 r4) const  {
    typedef typename SliceInfo<_Myt,T1,T2,T3,T4>::T_slice slice;
    return slice(noConst(), r1, r2, r3, r4);
  }

  // Assignment Operators
  ListInitializationSwitch<T_array,_Myt*> operator=(_Myt x) {
    return ListInitializationSwitch<T_array,_Myt*>(*this, x);
  }

  T_array& initialize(_Myt x) {
    (*this) = ArrayExpr<ArrayExprConstant<_Myt> >(x);
    return *this;
  }

  template<class T_expr>
  T_array& operator=(const et<T_expr>& expr) {
    evaluate(expr.unwrap(), _update<_Myt, typename T_expr::T_numtype>());
    return *this;
  }

  T_array& operator=(const T_array& x) {
    (*this) = ArrayExpr<ArrayIter<_Myt,_Rank> >(x.beginFast());
    return *this;
  }

#define ARRAY_UPDATE(op,name)                                                                           \
  template<class T> T_array& operator op(const T& expr) {                                               \
    evaluate(typename asExpr<T>::T_expr(expr), name<_Myt,typename asExpr<T>::T_expr::T_numtype>());     \
    return *this;                                                                                       \
  }

  ARRAY_UPDATE(+=, _plus_update)
  ARRAY_UPDATE(-=, _minus_update)
  ARRAY_UPDATE(*=, _multiply_update)
  ARRAY_UPDATE(/=, _divide_update)

public:
    template<class T_expr, class T_update>
    inline T_array& evaluate(T_expr expr, T_update);
    _Myt*  getInitializationIterator() { return data(); }

protected:
    void setupStorage() {
      ptrdiff_t stride = 1;
      for (ptrdiff_t n=0; n < _Rank; ++n) {
        const ptrdiff_t order = _Rank - 1 - n;
        stride_(order) = stride;
        stride *= length_(order);
      }

      // Allocate a block of memory
      ptrdiff_t numElem = size();
      if (numElem==0) MemoryBlockRef<_Myt>::changeToNullBlock();
      else  MemoryBlockRef<_Myt>::newBlock(numElem);
    }

    template<ptrdiff_t N2, class R0, class R1, class R2, class R3>
    void constructSlice(Array<_Myt,N2>& array, R0 r0, R1 r1, R2 r2, R3 r3);

    template<ptrdiff_t N2>
    void slice(ptrdiff_t& setRank, Range r, Array<_Myt,N2>& array, Vector<ptrdiff_t,N2>& rankMap, ptrdiff_t sourceRank);

    template<ptrdiff_t N2>
    void slice(ptrdiff_t& setRank, ptrdiff_t i, Array<_Myt,N2>& array, Vector<ptrdiff_t,N2>& rankMap, ptrdiff_t sourceRank);

    template<ptrdiff_t N2>
    void slice(ptrdiff_t&, nilOp, Array<_Myt,N2>&, Vector<ptrdiff_t,N2>&, ptrdiff_t) { }

    // length_ contains the extent of each rank.  E.g. a 10x20x30 array would have length_ = { 10, 20, 30}.
    // stride_ contains the stride to move to the next element along each rank.
    Vector<ptrdiff_t,_Rank> length_;
    Vector<ptrdiff_t,_Rank> stride_;
};

// Input and Output formatting for array
template<class T, ptrdiff_t _Rank>
std::ostream& operator<<(std::ostream& os, const Array<T,_Rank>& x) {
  for (ptrdiff_t i=0; i < _Rank; ++i) {
    os << x.extent(i);
    if (i != _Rank - 1) os << " x ";
  }

  os << std::endl << "[ ";

  const T * iter = x.data(), * end = x.data() + x.size();

  while (iter != end) {
    os << std::setw(9) << (*iter) << " ";
    ++iter;
  }

  os << "]" << std::endl;
  return os;
}

template<class T, ptrdiff_t _Rank>
std::istream& operator>>(std::istream& is, Array<T,_Rank>& x) {
  Vector<ptrdiff_t,_Rank> extent;
  char sep;

  // Read the extent vector: this is separated by 'x's, e.g.
  // 3 x 4 x 5

  for (ptrdiff_t i=0; i < _Rank; ++i) {
    is >> extent(i);
    if (i != _Rank - 1) is >> sep;
  }

  is >> sep;

  x.resize(extent);

  T * iter = x.data(), *end = x.data() + x.size();

  while (iter != end) {
    is >> (*iter);
    ++iter;
  }

  is >> sep;
  return is;
}

template<class _Myt,ptrdiff_t _Rank> template<class T_expr>
Array<_Myt,_Rank>::Array(ArrayExpr<T_expr> expr) {
  Vector<ptrdiff_t,_Rank> extent; // Determine extent of the array expression
  for (ptrdiff_t i=0; i<_Rank; ++i) extent(i) = expr.ubound(i) + 1;

  Array<_Myt,_Rank> A(extent);
  A = expr;
  reference(A);
}

// construct sub-array methods
template<class _Myt, ptrdiff_t _Rank> template<ptrdiff_t N_rank2, class R0, class R1, class R2, class R3>
void Array<_Myt,_Rank>::constructSlice(Array<_Myt,N_rank2>& array, R0 r0, R1 r1, R2 r2, R3 r3) {
  MemoryBlockRef<_Myt>::changeBlock(array);

  ptrdiff_t setRank = 0;

  Vector<ptrdiff_t, N_rank2> rankMap;
  slice(setRank, r0, array, rankMap, 0);
  slice(setRank, r1, array, rankMap, 1);
  slice(setRank, r2, array, rankMap, 2);
  slice(setRank, r3, array, rankMap, 3);
}

template<class _Myt, ptrdiff_t _Rank> template<ptrdiff_t N_rank2>
void Array<_Myt,_Rank>::slice(ptrdiff_t& setRank, Range r, Array<_Myt,N_rank2>& array, Vector<ptrdiff_t,N_rank2>& rankMap, ptrdiff_t sourceRank) {
  rankMap(sourceRank) = setRank;
  length_(setRank) = array.extent(sourceRank);
  stride_(setRank) = array.stride(sourceRank);
  slice(setRank, r);
  ++setRank;
}

template<class _Myt,ptrdiff_t _Rank> template<ptrdiff_t N2>
void Array<_Myt,_Rank>::slice(ptrdiff_t&, ptrdiff_t i, Array<_Myt,N2>& array, Vector<ptrdiff_t,N2>& rankMap, ptrdiff_t sourceRank) {
  rankMap(sourceRank) = -1;
  data_ += i * array.stride(sourceRank);
}

/*
* After calling slice(ptrdiff_t rank, Range r), the array refers only to the
* Range r of the original array.
* e.g. Array<ptrdiff_t,1> x(100);
*      x.slice(firstRank, Range(25,50));
*      x = 0;       // Sets elements 25..50 of the original array to 0
*/
template<class T,ptrdiff_t _Rank>
void Array<T,_Rank>::slice(ptrdiff_t rank, Range r) {
  size_t first = r.first(0);
  size_t last  = r.last(ubound(rank));

  length_(rank) = last - first + 1;
  size_t offset = first * stride_(rank);
  data_ += offset;
}

// Assign an expression to an array, and evaluate it.
template<class T, ptrdiff_t _Rank> template<class T_expr, class T_update>
inline Array<T,_Rank>& Array<T,_Rank>::evaluate(T_expr expr, T_update) {
  if (size() == 0) return *this;

  const ptrdiff_t maxRank = ordering(0);

  ArrayIter<T,_Rank> iter(*this);
  for (ptrdiff_t i=1; i < _Rank; ++i) iter.push(ordering(i));

  iter.loadStride(maxRank);

  Vector<ptrdiff_t,_Rank> index, last;

  index = 0;
  last = length_;

  while (true) {
    for (index(maxRank) = 0; index(maxRank) < last(maxRank); ++index(maxRank)) {
      T_update::update(*const_cast<T*>(iter.data()), expr(index));
      iter.advance();
    }

    ptrdiff_t j = 1;
    for (; j < _Rank; ++j) {
      iter.pop(ordering(j));
      iter.loadStride(ordering(j));
      iter.advance();

      index(ordering(j-1)) = 0;
      ++index(ordering(j));
      if (index(ordering(j)) != last(ordering(j))) break;
    }

    if (j == _Rank) break;

    for (; j > 0; --j) iter.push(ordering(j));
    iter.loadStride(maxRank);
  }
  return *this;
}

// Make this array a view of another array's data.
template<class _Myt, ptrdiff_t _Rank>
void Array<_Myt,_Rank>::reference(const Array<_Myt,_Rank>& array) {
  length_ = array.length_;
  stride_ = array.stride_;
  MemoryBlockRef<_Myt>::changeBlock(array.noConst());
}

// Array iterators (for et)
template<class _Myt, ptrdiff_t _Rank>
class ArrayIter {
public:
  typedef _Myt          T_numtype;
  typedef Array<_Myt,_Rank> T_array;
  static const size_t rank = _Rank;

  ArrayIter(const T_array& array)
    : array_(array)
  {
    data_ = array.data();
  }

  ~ArrayIter() {}

  _Myt operator()(const Vector<ptrdiff_t,_Rank>& i) { return array_(i); }
  size_t ordering(ptrdiff_t rank) { return array_.ordering(rank); }
  size_t lbound(ptrdiff_t rank) { return 0; }
  size_t ubound(ptrdiff_t rank) { return array_.ubound(rank); }
  void push(ptrdiff_t position)                    { stack_(position) = data_; }
  void pop(ptrdiff_t position)                     { data_ = stack_(position); }
  void advance()                             { data_ += stride_; } // stride maybe 2 or 3...
  void loadStride(ptrdiff_t rank)                  { stride_ = array_.stride(rank); }
  const _Myt * data()          const { return data_; }
private:
  const _Myt *              data_;
  const T_array&         array_;
  Vector<const _Myt*,_Rank> stack_;
  ptrdiff_t              stride_;
};

template<class T_expr>
class ArrayExpr
  : public et<ArrayExpr<T_expr> >
{
public:
  typedef typename T_expr::T_numtype T_numtype;
  static const size_t rank = T_expr::rank;

  template<class T>
  ArrayExpr(const T& a)
    : iter_(a)
  { }

  template<class T1, class T2>
  ArrayExpr(const T1& a, const T2& b)
    : iter_(a, b)
  { }

  template<ptrdiff_t _Rank>
  T_numtype operator()(const Vector<ptrdiff_t,_Rank>& i) { return iter_(i); }

  ptrdiff_t ordering(ptrdiff_t rank)  { return iter_.ordering(rank); }
  ptrdiff_t lbound(ptrdiff_t rank)    { return iter_.lbound(rank); }
  ptrdiff_t ubound(ptrdiff_t rank)    { return iter_.ubound(rank); }
protected:
  ArrayExpr() { }
  T_expr iter_;
};

struct bounds {
  static ptrdiff_t compute_ordering(ptrdiff_t rank, ptrdiff_t order1, ptrdiff_t order2) {
    // The value INT_MIN/INT_MAX indicates that there are no arrays
    // in a subtree of the expression.  This logic returns
    // whichever ordering is available.  If there are two
    // conflicting ordering values, this is an error.

    if (order1 == order2)
      return order1;
    else if (order1 == INT_MIN)
      return order2;
    else if (order2 == INT_MIN)
      return order1;
    return 0;
  }

  static ptrdiff_t compute_lbound(ptrdiff_t rank, ptrdiff_t lbound1, ptrdiff_t lbound2){
    if (lbound1 == lbound2)
      return lbound1;
    else if (lbound1 == INT_MIN)
      return lbound2;
    else if (lbound2 == INT_MIN)
      return lbound1;
    return 0;
  }

  static ptrdiff_t compute_ubound(ptrdiff_t rank, ptrdiff_t ubound1, ptrdiff_t ubound2){
    if (ubound1 == ubound2)
      return ubound1;
    else if (ubound1 == INT_MAX)
      return ubound2;
    else if (ubound2 == INT_MAX)
      return ubound1;
    return 0;
  }
};

template<class T_expr, class T_op>
class ArrayExprUnaryOp {
public:
  typedef typename T_op::T_numtype T_numtype;
  static const size_t rank = T_expr::rank;

  ArrayExprUnaryOp(const T_expr& a)
    : iter_(a)
  { }

  ptrdiff_t ordering(ptrdiff_t rank)  { return iter_.ordering(rank); }
  ptrdiff_t lbound(ptrdiff_t rank)    { return iter_.lbound(rank); }
  ptrdiff_t ubound(ptrdiff_t rank)    { return iter_.ubound(rank); }
  template<ptrdiff_t _Rank>
  T_numtype operator()(const Vector<ptrdiff_t, _Rank>& i)    { return T_op::apply(iter_(i)); }
protected:
  ArrayExprUnaryOp() { }
  T_expr iter_;
};

template<class P_expr1, class P_expr2, class P_op>
class ArrayExprBinaryOp {
public:
  typedef typename P_op::T_numtype T_numtype;
  static const size_t rank = (P_expr1::rank > P_expr2::rank)
    ? P_expr1::rank : P_expr2::rank;

  template<class T1, class T2>
  ArrayExprBinaryOp(const T1& a, const T2& b)
    : iter1_(a), iter2_(b)
  { }

  template<ptrdiff_t _Rank>
  T_numtype operator()(const Vector<ptrdiff_t,_Rank>& i)
  { return P_op::apply(iter1_(i), iter2_(i)); }

  ptrdiff_t ordering(ptrdiff_t rank){
    return bounds::compute_ordering(rank, iter1_.ordering(rank),iter2_.ordering(rank));
  }

  ptrdiff_t lbound(ptrdiff_t rank) {
    return bounds::compute_lbound(rank, iter1_.lbound(rank),iter2_.lbound(rank));
  }

  ptrdiff_t ubound(ptrdiff_t rank) {
    return bounds::compute_ubound(rank, iter1_.ubound(rank),iter2_.ubound(rank));
  }
protected:
  ArrayExprBinaryOp() { }
  P_expr1 iter1_;
  P_expr2 iter2_;
};

//  A traits class that provides the return type of a binary operation.
template <template <class T1> class OP, class O1>
struct UnaryExprResult {
  typedef ArrayExpr<ArrayExprUnaryOp<
    typename asExpr<O1>::T_expr,
    OP<typename asExpr<O1>::T_expr::T_numtype> > > T_result;
};

template <template <class T1, class T2> class OP, class O1, class O2>
struct BinaryExprResult {
  typedef ArrayExpr<ArrayExprBinaryOp<
    typename asExpr<O1>::T_expr,
    typename asExpr<O2>::T_expr,
    OP<typename asExpr<O1>::T_expr::T_numtype,
    typename asExpr<O2>::T_expr::T_numtype> > > T_result;
};

#define ARRAY_ET_BINARY(name, applic)                                        \
  template <class T1,class T2>                                                      \
  inline typename BinaryExprResult<applic,T1,T2>::T_result                              \
  name(const et<T1>& d1,const et<T2>& d2) {                                       \
  typedef typename BinaryExprResult<applic,T1,T2>::T_result result;                 \
  return result(asExpr<T1>::getExpr(d1.unwrap()), asExpr<T2>::getExpr(d2.unwrap()));  \
  }

#define ARRAY_ET_BINARY_SCALAR(name, applic, sca)              \
  template<class T>                                                      \
  inline typename BinaryExprResult<applic,sca,T>::T_result                       \
  name(const sca d1, const et<T>& d2) {                                  \
    typedef typename BinaryExprResult<applic,sca,T>::T_result result;   \
    return result(asExpr<sca >::getExpr(d1), asExpr<T>::getExpr(d2.unwrap()));  \
  }                                                                         \
  template<class T>                                                      \
  inline typename BinaryExprResult<applic,T,sca >::T_result                      \
  name(const et<T>& d1, const sca d2) {                                  \
    typedef typename BinaryExprResult<applic,T,sca >::T_result result;  \
    return result(asExpr<T>::getExpr(d1.unwrap()), asExpr<sca>::getExpr(d2));  \
  }

#define ARRAY_ET_UNARY(name,functor)                           \
  template <class T1>                                                    \
  inline typename UnaryExprResult<functor,T1>::T_result name(const et<T1>& d1) {  \
    typedef typename UnaryExprResult<functor,T1>::T_result result;      \
    return result(asExpr<T1>::getExpr(d1.unwrap()));                      \
  }
  ARRAY_ET_UNARY(operator+, UnaryPlus)
  ARRAY_ET_UNARY(operator-, UnaryMinus)

  ARRAY_ET_BINARY(operator+,  Add)
  ARRAY_ET_BINARY(operator-,  Subtract)
  ARRAY_ET_BINARY(operator*,  Multiply)
  ARRAY_ET_BINARY(operator/,  Divide)
  ARRAY_ET_BINARY(min, _Min)
  ARRAY_ET_BINARY(max, _Max)

#define ARRAY_ET_SCALAR_OPS(sca)                            \
  ARRAY_ET_BINARY_SCALAR(operator+,  Add, sca)                \
  ARRAY_ET_BINARY_SCALAR(operator-,  Subtract, sca)           \
  ARRAY_ET_BINARY_SCALAR(operator*,  Multiply, sca)           \
  ARRAY_ET_BINARY_SCALAR(operator/,  Divide, sca)             \
  ARRAY_ET_BINARY_SCALAR(min, _Min, sca)                   \
  ARRAY_ET_BINARY_SCALAR(max, _Max, sca)                   \

  ARRAY_ET_SCALAR_OPS(size_t)
  ARRAY_ET_SCALAR_OPS(ptrdiff_t)
  ARRAY_ET_SCALAR_OPS(float)
  ARRAY_ET_SCALAR_OPS(double)
  ARRAY_ET_SCALAR_OPS(std::complex<float>)
  ARRAY_ET_SCALAR_OPS(std::complex<double>)

    // Unary functions that apply only to complex<T> and return T
#define BZ_DEFINE_UNARY_CFUNC2(name,fun)                       \
  template<class T>                                  \
  struct name;                                                   \
  \
  template<class T>                                           \
  struct name<std::complex<T> > {                                    \
    typedef T T_numtype;                                       \
    static inline T_numtype apply(std::complex<T> a) { return fun(a); }   \
  };

BZ_DEFINE_UNARY_CFUNC2(Fn_imag,std::imag)
BZ_DEFINE_UNARY_CFUNC2(Fn_norm,std::norm)
BZ_DEFINE_UNARY_CFUNC2(Fn_real,std::real)
BZ_DEFINE_UNARY_CFUNC2(Fn_abs,std::abs) // this function don't quite fit the usual patterns

    // Binary functions that return type based on type promotion
#define BINARY_FUNC(name,fun)                            \
  template<class T1, class T2>                                 \
  struct name {                                                      \
    typedef _PROMOTE(T1,T2) T_numtype;                          \
    static inline T_numtype apply(T1 a, T2 b) { return fun(a,b); } \
  };

BINARY_FUNC(Fn_atan2,std::atan2)
BINARY_FUNC(Fn_pow,std::pow)
ARRAY_ET_UNARY(abs,   Fn_abs)
ARRAY_ET_UNARY(acos,  Fn_acos)
ARRAY_ET_UNARY(asin,  Fn_asin)
ARRAY_ET_UNARY(atan,  Fn_atan)
ARRAY_ET_UNARY(ceil,  Fn_ceil)
ARRAY_ET_UNARY(cos,   Fn_cos)
ARRAY_ET_UNARY(exp,   Fn_exp)
ARRAY_ET_UNARY(fabs,  Fn_fabs)
ARRAY_ET_UNARY(floor, Fn_floor)
ARRAY_ET_UNARY(log,   Fn_log)
ARRAY_ET_UNARY(log10, Fn_log10)
ARRAY_ET_UNARY(sin,   Fn_sin)
ARRAY_ET_UNARY(sqrt,  Fn_sqrt)
ARRAY_ET_UNARY(tan,   Fn_tan)
ARRAY_ET_UNARY(conj,  Fn_conj)
ARRAY_ET_UNARY(imag,  Fn_imag)
ARRAY_ET_UNARY(norm,  Fn_norm)
ARRAY_ET_UNARY(real,  Fn_real)
ARRAY_ET_BINARY(atan2,Fn_atan2)
ARRAY_ET_BINARY(pow,  Fn_pow)

#define ARRAY_ET_SCALAR_FUNCS(sca)                   \
  ARRAY_ET_BINARY_SCALAR(atan2,     Fn_atan2, sca)     \
  ARRAY_ET_BINARY_SCALAR(pow,       Fn_pow, sca)       \

ARRAY_ET_SCALAR_FUNCS(ptrdiff_t)
ARRAY_ET_SCALAR_FUNCS(float)
ARRAY_ET_SCALAR_FUNCS(double)

template<class T>
class ReduceMin {
public:
  ReduceMin() { min_ = std::numeric_limits<T>::max(); }

  bool operator()(T x) {
    if (x < min_) min_ = x;
    return true;
  }

  T result() { return min_; }
  static const char* name() { return "min"; }
protected:
  T min_;
};

template<class T>
class ReduceMax {
public:
  typedef T T_resulttype;
  typedef T T_numtype;

  ReduceMax() { reset(); }

  bool operator()(T x) {
    if (x > max_) max_ = x;
    return true;
  }

  T result() { return max_; }
  void reset() { max_ = std::numeric_limits<T>::lowest(); }
  static const char* name() { return "max"; }
protected:
  T max_;
};

template<class P_sourcetype, typename P_resulttype = P_sourcetype>
class ReduceSum {
public:
  typedef P_sourcetype T_sourcetype;
  typedef P_resulttype T_resulttype;
  typedef T_resulttype T_numtype;

  ReduceSum() { reset(); }

  bool operator()(T_sourcetype x) {
    sum_ += x;
    return true;
  }
  T_resulttype result() { return sum_; }
  void reset() { sum_ = T_resulttype(); } // set to zero
  static const char* name() { return "sum"; }
protected:
  T_resulttype sum_;
};

template<class T_expr, class T_reduction>
typename T_reduction::T_resulttype reduceWithIndexTraversal(T_expr expr, T_reduction reduction) {
  reduction.reset();
  const ptrdiff_t rank = T_expr::rank;
  Vector<ptrdiff_t,T_expr::rank> index, first, last;

  for (ptrdiff_t i=0; i<rank; ++i) {
    index(i) = expr.lbound(i);
    first(i) = index(i);
    last(i) = expr.ubound(i) + 1;
  }

  const ptrdiff_t maxRank = rank - 1;
  ptrdiff_t lastlbound = expr.lbound(maxRank);
  ptrdiff_t lastubound = expr.ubound(maxRank);
  ptrdiff_t lastIndex = lastubound + 1;
  bool loopFlag = true;

  while(loopFlag) {
    for (index(maxRank)=lastlbound;index(maxRank)<lastIndex;++index(maxRank))
      if (!reduction(expr(index))) {
        loopFlag = false;
        break;
      }

      ptrdiff_t j = rank-2;
      for (; j >= 0; --j) {
        index(j+1) = first(j+1);
        ++index(j);
        if (index(j) != last(j)) break;
      }

      if (j < 0) break;
  }
  return reduction.result();
}

#define ARRAY_FULL_REDUCE(fn,reduction)                         \
template<class T_expr>                                               \
inline typename reduction<typename T_expr::T_numtype>::T_resulttype    \
fn(ArrayExpr<T_expr> expr) {                                                                       \
  return reduceWithIndexTraversal(expr,reduction<typename T_expr::T_numtype>());   \
}                                                                       \
template<class _Myt, ptrdiff_t _Rank>                                                    \
inline typename reduction<_Myt>::T_resulttype                                          \
fn(const Array<_Myt,_Rank>& array) {                                                 \
  return reduceWithIndexTraversal(array.beginFast(), reduction<_Myt>());         \
}

ARRAY_FULL_REDUCE(sum, ReduceSum)
ARRAY_FULL_REDUCE(min, ReduceMin)
ARRAY_FULL_REDUCE(max, ReduceMax)

} // end of namespace

#endif
