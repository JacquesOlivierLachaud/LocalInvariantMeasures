#pragma once

#include <DGtal/base/Common.h>
#include <DGtal/math/linalg/SimpleMatrix.h>
#include <DGtal/math/linalg/EigenDecomposition.h>

struct KernelUniform {
  double operator()( double x2 ) const
  { return 1.0; }
};

struct KernelGaussian {
  double _s2;
  KernelGaussian( double s2 ) : _s2( s2 ) {}
  double operator()( double x2 ) const
  { return exp( -x2/(2*_s2) ); }
};

///////////////////////////////////////////////////////////////////////////////
// PRINCIPAL COMPONENT ANALYSIS
///////////////////////////////////////////////////////////////////////////////
template < typename TRealPoint, typename TKernelFct >
struct WeightedPCA
{
  static const DGtal::Dimension dim = TRealPoint::dimension;
  typedef TRealPoint RealPoint;  
  typedef TRealPoint RealVector;
  typedef TKernelFct KernelFct;
  typedef typename TRealPoint::Coordinate   Scalar;
  typedef DGtal::SimpleMatrix< Scalar,  dim, dim > RealTensor;

  KernelFct   myKernel; ///< kernel function for computing weights
  RealPoint   myC; ///< Point where the analysis is performed
  std::array< std::size_t, 2 * dim > mySum1;
  std::array< Scalar,      2 * dim > mySumW;  
  std::array< RealVector,  2 * dim > mySumWX;
  std::array< RealTensor,  2 * dim > mySumWX2;
  std::array< RealPoint,   2 * dim > myBarycenters;
  RealPoint   myBarycenter;
  std::size_t myTotal1;    ///< number of datas
  
  /// Default constructor. The object is invalid
  WeightedPCA() = default;
  /// Copy constructor. Default.
  WeightedPCA( const WeightedPCA& other ) = default;

  /// Constructor from center point \a p
  /// @param K the kernel for assigning weights
  /// @param p the new center
  WeightedPCA( const KernelFct& K, const RealPoint& p )
  {
    init( K, p );
  }
  
  /// Reset the object and choose a new center.
  /// @param K the kernel for assigning weights
  /// @param p the new center
  void init( const KernelFct& K, const RealPoint& p )
  {
    clear();
    myKernel = K;
    myC      = p;
  }
  
  /// Clears the object. It is then invalid.
  void clear()
  {
    RealTensor nullT;
    for ( auto& n : mySum1  )       n = 0;
    for ( auto& w : mySumW  )       w = 0;
    for ( auto& v : mySumWX  )      v = RealVector::zero;
    for ( auto& t : mySumWX2 )      t = nullT;
    for ( auto& v : myBarycenters ) v = RealVector::zero;    
    myC = RealVector::zero;
    myBarycenter = RealVector::zero;
  }

  /// Adds a data point
  void add( const RealPoint& q )
  {
    RealVector x   = q - myC;
    Scalar     d2  = x.squaredNorm();
    Scalar     w   = myKernel( d2 );
    RealVector wx  = w*x;
    RealTensor wx2 = product( wx, x );
    auto      orth = orthants( x );
    Scalar     f   = 1.0 / orth.size();
    w   *= f;
    wx  *= f;
    wx2 *= f;
    for ( auto k : orth )
      {
	mySum1  [ k ] += 1;
	mySumW  [ k ] += w;
	mySumWX [ k ] += wx;
	mySumWX2[ k ] += wx2;
      }
    myTotal1 += 1;
  }

  // ------------------------------ PCA services ------------------------------

  /// @param k the dimension and axis orientation as an integer below 2*dim (2*i, 2*i+1)
  /// @return the number of samples in this direction.
  std::size_t size( DGtal::Dimension k ) const { return mySum1[ k ]; }
  /// @return the total number of samples.
  std::size_t size() const { return myTotal1; }
  /// @param k the dimension and axis orientation as an integer below 2*dim (2*i, 2*i+1)
  /// @return the total weight of samples in this direction.
  Scalar weight( DGtal::Dimension k ) const { return mySumW[ k ]; }
  /// @return the total weight of samples
  Scalar weight() const
  {
    Scalar    w = 0.0;
    for ( auto k = 0; k < 2*dim; k++ ) w += mySumW[ k ];
    return w;
  }
  /// @param k the dimension and axis orientation as an integer below 2*dim (2*i, 2*i+1)
  /// @return the barycenter in this direction
  RealPoint barycenter( DGtal::Dimension k ) const
  {
    return mySumWX[ k ] / mySumW[ k ];
  }
  /// @return the global barycenter of the PCA, i.e. E[X]
  RealPoint barycenter() const
  {
    RealPoint c = RealPoint::zero;
    Scalar    w = 0.0;
    for ( auto k = 0; k < 2*dim; k++ )
      {
	c += mySumWX[ k ];
	w += mySumW [ k ];
      }
    return c / w;
  }
  /// @param k the dimension and axis orientation as an integer below 2*dim (2*i, 2*i+1)
  /// @return the covariance matrix in this direction
  RealTensor covariance( DGtal::Dimension k ) const
  {
    const RealPoint b = barycenter( k );
    return ( mySumWX2[ k ] / weight( k ) ) - product( b, b );
  }
  /// @return the covariance matrix
  RealTensor covariance() const
  {
    RealTensor t;
    const RealPoint b = barycenter();
    for ( auto k = 0; k < 2*dim; k++ )
      t += mySumWX2[ k ];
    return ( t / weight() ) - product( b, b );
  }
  
  // ----------------------------- utility services ------------------------------

  /// @param M any symmetric definite positive matrix
  ///
  /// @return a pair (V,E) where V are the eigen vectors in columns,
  /// and E are the eigenvalues, sorted from smallest to highest.
  static
  std::pair< RealTensor, RealVector > decomposition( const RealTensor& M )
  {
    RealTensor        V;
    RealVector        E;
    DGtal::EigenDecomposition< 3, Scalar >::getEigenDecomposition( M, V, E );
    return std::make_pair( V, E );
  }

  /// @param d any vector
  /// @return the vector of axis/orientation where the vector \a d lies.
  static
  std::vector< DGtal::Dimension > orthants( const RealVector& d )
  {
    std::vector< DGtal::Dimension > orths;
    const auto m = d.normInfinity();
    for ( auto k = 0; k < dim; k++ )
      {
	if ( d[ k ] == m  ) orths.push_back( 2*k   );
	if ( d[ k ] == -m ) orths.push_back( 2*k+1 );
      }
    return orths;
  }

  /// @param x any vector
  /// @param y any vector
  /// @return the tensor product of \a x and \a y.
  static
  RealTensor product( const RealVector& x, const RealVector& y )
  {
    RealTensor t;
    for ( auto i = 0; i < dim; i++ )
      for ( auto j = 0; j < dim; j++ )
	t( i, j ) = x[ i ] * y[ j ];
    return t;
  }

  /// Valid only in 3D
  static
  void makeEllipsoid( std::vector< std::vector< std::size_t > >& faces,
		      std::vector< RealPoint >& points,
		      const RealPoint& c, const RealTensor& M,
		      std::size_t m, std::size_t n )
  {
    typedef std::size_t Size;
    m = std::max( m, (Size)1 ); // nb latitudes (except poles)
    n = std::max( n, (Size)3 ); // nb longitudes
    const Size nbv = 2 + n * m;
    const auto fv = [n] (Size i, Size j) -> Size { return i * n + j + (Size)1; };
    // vertices are numbered as follows
    //         0        : bottom pole
    //         1 --    m: first row
    //       m+1 --  2*m: second row
    // ...
    // (n-1)*m+1 --  n*m: before last row
    //     n*m+1        : top pole
    points.resize( nbv );
    faces.clear();
    for ( Size j = 0; j < n; ++j )
      faces.push_back( std::vector< Size > { 0u, fv( 0, (j+1) % n ), fv( 0, j ) } ); 
    for ( Size i = 0; i < m-1; ++i )
      for ( Size j = 0; j < n; ++j )
	{
	  faces.push_back( std::vector< Size >
			   { fv( i, j ), fv( i, (j+1) % n ),
			     fv( i+1, (j+1) % n ), fv( i+1, j ) } );
	}
    for ( Size j = 0; j < n; ++j )
      faces.push_back( std::vector< Size > { fv( m-1, j ), fv( m-1, (j+1) % n ), m*n+(Size)1 } );
    RealVector E;
    RealTensor V;
    std::tie( V, E ) = decomposition( M );
    E[ 0 ] = sqrt( std::max( 0.0, E[ 0 ] ) );
    E[ 1 ] = sqrt( std::max( 0.0, E[ 1 ] ) );
    E[ 2 ] = sqrt( std::max( 0.0, E[ 2 ] ) );    
    for ( Size i = 0; i < m; ++i )
      for ( Size j = 0; j < n; ++j )
	{
	  const Scalar theta = ( 2.0 * M_PI * (double) j ) / (double) n;
	  const Scalar   phi = ( M_PI * (double) (i+1) ) / (double) (m+1) - 0.5 * M_PI;
	  points[ fv( i, j ) ] = c
	    + E[ 2 ] * cos( theta ) * cos( phi ) * V.column( 2 )
	    + E[ 1 ] * sin( theta ) * cos( phi ) * V.column( 1 )
	    + E[ 0 ] * sin( phi ) * V.column( 0 );
	}
    points[ 0       ] = c - E[ 0 ] * V.column( 0 );
    points[ m*n + 1 ] = c + E[ 0 ] * V.column( 0 );
  }
  
};

