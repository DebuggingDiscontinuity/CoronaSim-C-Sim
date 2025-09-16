// updated
//
// Matrix<_Myt,N,M>
#pragma once
#ifndef __TINYMAT__
#define __TINYMAT__
#include "tinyvec.h"

namespace nym {

// Tiny Matrix Expressions
template<typename T_expr>
class tinyMatExpr {
public:
	typedef typename T_expr::T_numtype T_numtype;

	tinyMatExpr(T_expr expr)
		: expr_(expr)
	{ }

	T_numtype operator()(size_t i, size_t j) const	{ return expr_(i,j); }
protected:
	T_expr expr_;
};

template<size_t nRow, size_t nCol, size_t I, size_t J>
class metaMatAssign2 {
public:
	static const size_t go = (J < nCol - 1) ? 1 : 0;

	template<typename T_mat, typename T_expr, typename T_updater>
	static inline void f(T_mat& mat, T_expr expr, T_updater u) {
		u.update(mat(I,J), expr(I,J));
		metaMatAssign2<nRow * go, nCol * go, I * go, (J+1) * go>::f(mat, expr, u);
	}
};

template<>
class metaMatAssign2<0,0,0,0> {
public:
	template<typename T_mat, typename T_expr, typename T_updater>
	static inline void f(T_mat&, T_expr, T_updater) { }
};

template<size_t nRow, size_t nCol, size_t I> 
class metaMatAssign {
public:
	static const size_t go = (I < nRow-1) ? 1 : 0;

	template<typename T_mat, typename T_expr, typename T_updater>
	static inline void f(T_mat& mat, T_expr expr, T_updater u) {
		metaMatAssign2<nRow, nCol, I, 0>::f(mat, expr, u);
		metaMatAssign<nRow * go, nCol * go, (I+1) * go>::f(mat, expr, u);
	}
};

template<>
class metaMatAssign<0,0,0> {
public:
	template<typename T_mat, typename T_expr, typename T_updater>
	static inline void f(T_mat&, T_expr, T_updater) { }
};

template<typename _Myt, size_t nRow, size_t nCol>
class Matrix {
public:
    typedef _Myt T_numtype;
    typedef Matrix<T_numtype,nRow,nCol> T_matrix;

    Matrix() { }

    T_numtype* data()                { return data_; }
    const T_numtype* data() const        { return data_; }
    T_numtype& operator()(size_t i, size_t j)    { return data_[i*nCol + j]; }
    T_numtype operator()(size_t i, size_t j) const    { return data_[i*nCol + j]; }

    // Scalar operand
    ListInitializationSwitch<T_matrix,T_numtype*>
    operator=(T_numtype x) {
        return ListInitializationSwitch<T_matrix,T_numtype*>(*this, x);
    }

    template<typename T_expr>
    Matrix<T_numtype, nRow, nCol>&
    operator=(tinyMatExpr<T_expr> expr) {
        metaMatAssign<nRow, nCol, 0>::f(*this, expr,_update<T_numtype, typename T_expr::T_numtype>());
        return *this;
    }

    void initialize(T_numtype x) { 
		T_numtype *p = data_, *q = data_ + nRow*nCol;
		while (p!=q) *p++ = x;
    }

    T_numtype* getInitializationIterator()  { return data(); }
protected:
    T_numtype data_[nRow*nCol];
};

template <typename T, size_t nRow, size_t nCol>
std::ostream& operator<<(std::ostream& os, const Matrix<T,nRow,nCol>& x) {
	os << "(" << nRow << "," << nCol << "): " << std::endl;
	for (size_t i=0; i < nRow; ++i) {
		os << " [ ";
		for (size_t j=0; j < nCol; ++j) {
			os << std::setw(25) << x(i,j);
			if (!((j+1)%7)) os << std::endl << "  ";
		}
		os << " ]" << std::endl;
	}
	return os;
}

template <typename T, size_t nRow, size_t nCol>
std::istream& operator>>(std::istream& is, Matrix<T,nRow,nCol>& x) {
	size_t rows, columns;
	char sep;

	is >> rows >> columns;

	for (size_t i=0; i < nRow; ++i) {
		is >> sep;
		for (size_t j = 0; j < nCol; ++j) is >> x(i,j);
		is >> sep;
	}
	return is;
}

// Template metaprogram for matrix-vector multiplication
template<size_t nRow, size_t nCol, size_t J>
class metaMatVecrProd2 {
public:
	static const size_t go = J < (nCol-1) ? 1 : 0;

	template<typename T1, typename T2> 
	static inline _PROMOTE(T1, T2)
	f(const T1* matrix, const T2* vector, size_t i) {
		return matrix[i*nCol + J]	* vector[J]
		+ metaMatVecrProd2<nRow * go, nCol * go, (J+1)*go>::f(matrix, vector, i);
	}
};

template<>
class metaMatVecrProd2<0,0,0> {
public:
	static inline nilOp f(const void*, const void*, size_t)
	{ return nilOp(); }
};


template<typename T1, typename T2, size_t nRow, size_t nCol>
class tinyMatVecProd {
public:
	typedef _PROMOTE(T1, T2) T_numtype;

	tinyMatVecProd(const tinyMatVecProd<T1,T2, nRow, nCol>& z)
		: matrix_(z.matrix_), vector_(z.vector_)
	{ }

	tinyMatVecProd(const T1* matrix, const T2* vector)
		: matrix_(matrix), vector_(vector)
	{ }

	size_t suggestLength() const { return nRow; }
	T_numtype access(size_t i) const {
		return metaMatVecrProd2<nRow, nCol, 0>::f(matrix_, vector_, i);
	}
protected:
	const T1* matrix_;
	const T2* vector_;
};

template<typename T1, typename T2, size_t nRow, size_t nCol, ptrdiff_t nc>
inline vecExpr<tinyMatVecProd<T1, T2, nRow, nCol> >
product(const Matrix<T1,nRow,nCol>& matrix, const Vector<T2,nc>& vector) {
	typedef tinyMatVecProd<T1, T2, nRow, nCol> T_expr;
	return vecExpr<T_expr>(T_expr(matrix.data(), vector.data()));
}

// Template metaprogram for matrix-matrix multiplication
template<size_t nRow1, size_t nCol, size_t nCol2, size_t K>
class metaMatMatProd {
public:
	static const size_t go = (K != nCol - 1) ? 1 : 0;

	template<typename T1, typename T2>
	static inline _PROMOTE(T1, T2)
	f(const T1* mat1, const T2* mat2, size_t i, size_t j) {
		return mat1[i*nCol + K] * mat2[K*nCol2 + j]
		+ metaMatMatProd<nRow1*go, nCol*go, nCol2*go,  (K+1)*go>::f(mat1, mat2, i, j);
	}
};

template<>
class metaMatMatProd<0,0,0,0> {
public:
	static inline nilOp f(const void*, const void*, size_t, size_t)
	{ return nilOp(); }
};

template<typename T1, typename T2, size_t nRow1, size_t nCol,size_t nCol2>
class tinyMatMatProd {
public:
	typedef _PROMOTE(T1, T2) T_numtype;

	tinyMatMatProd(const T1* mat1, const T2* mat2)
		: mat1_(mat1), mat2_(mat2)
	{ }

	tinyMatMatProd(const tinyMatMatProd<T1,T2, nRow1, nCol, nCol2>& x)
		: mat1_(x.mat1_), mat2_(x.mat2_)
	{ }

	T_numtype operator()(size_t i, size_t j) const {
		return metaMatMatProd<nRow1,nCol,nCol2, 0>::f(mat1_, mat2_, i, j);
	}
protected:
	const T1* mat1_;
	const T2* mat2_;    
};

template<typename T1, typename T2, size_t nRow1, size_t nCol1, size_t nCol2>
inline tinyMatExpr<tinyMatMatProd<T1, T2, nRow1, nCol1, nCol2> >
product(const Matrix<T1,nRow1,nCol1>& a, const Matrix<T2,nCol1,nCol2>& b) {
	typedef tinyMatMatProd<T1, T2,nRow1, nCol1, nCol2> T_expr;
	return tinyMatExpr<T_expr>(T_expr(a.data(), b.data()));
}

}

#endif
