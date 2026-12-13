/**
 Copyright (c) 2026
 Jacques-Olivier Lachaud (\c jacques-olivier.lachaud@univ-savoie.fr)
 Laboratory of Mathematics (CNRS, UMR 5127), University Savoie Mont Blanc, France,
 
All rights reserved.

Redistribution and use in source and binary forms, with or without
modification, are permitted provided that the following conditions are met:
* Redistributions of source code must retain the above copyright
  notice, this list of conditions and the following disclaimer.

* Redistributions in binary form must reproduce the above copyright
  notice, this list of conditions and the following disclaimer in the
  documentation and/or other materials provided with the distribution.

* Neither the name of the <organization> nor the names of its 
  contributors may be used to endorse or promote products derived from
  this software without specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
"AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR
A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL <COPYRIGHT
HOLDER> BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL,
EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO,
PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR
PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF
LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING
NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
*/

#pragma once
#include <cmath>
#include <algorithm>
#include <stack>
#include <vector>
#include <limits>
#include <DGtal/kernel/PointVector.h>
#include "Projector.h"
#include "LinearKDTree.h"
#include "WeightedPCA.h"

/**
 * @file DimAnalyzer.h
 * @author Jacques-Olivier Lachaud (\c jacques-olivier.lachaud@univ-savoie.fr)
 * Laboratory of Mathematics (CNRS, UMR 5127), University Savoie Mont Blanc, France
 *
 * @date 2026/08/06
 *
 */

namespace DGtal {


  
  /**
   * @brief A structure to analyse nD digital data through projections.
   *
   * @tparam dim the dimension of input data
   * @tparam dimension the dimension of each point, i.e. its array size.
   */
  template < Dimension dim, typename TInteger >
  struct DimAnalyzer
  {
    typedef TInteger Integer;
    typedef std::size_t Index;
    typedef PointVector< dim, Integer >        Point;
    typedef PointVector< dim, double >         RealVector;
    typedef std::vector< double >              doubles;
    typedef std::array< double, dim+1 >        data_array;
    typedef ::DGtal::Projector< dim, Integer > Projector;
    typedef LinearKDTree< Point >              KDTree;
    typedef WeightedPCA< RealVector, KernelUniform > PCA;
    typedef typename PCA::RealTensor           RealTensor;
    typedef DGtal::SpaceND< dim, Integer >     Space;
    typedef DGtal::HyperRectDomain< Space >    Domain;
    typedef DGtal::MetricAdjacency< Space, 1 >     Adj1;
    typedef DGtal::MetricAdjacency< Space, dim >   AdjD;
    typedef DGtal::DigitalTopology< AdjD, Adj1 >   DT;

    // tool
    Projector P; /// the projector used for all projections
    
    // input
    std::vector< Point > points;    // input data points
    KDTree               proximity; // proximity structure

    // connectedness
    Domain               domain;
    Adj1                 adj1;
    AdjD                 adjD;
    DT                   dt;
    
    // output
    std::vector<data_array> w;         // measures
    std::vector<int>        dims;      // most probable dimension
    std::vector<doubles>    dim_probs; // dimension probabilities
    std::vector<doubles>    half_dim_probs; // dimension probabilities if bdry/int
    std::vector<double>     bdry_probs;    // probability of being a boundary point
    std::vector<double>     thicknesses; // thickness (1 is normal)
    std::vector<doubles>    sum_half_dim_probs; // sums within a neighborhood
    
    DimAnalyzer() : dt( adjD, adj1, DGtal::DigitalTopologyProperties::JORDAN_DT )
    {
    }

    void init( const std::vector< Point >& p )
    {
      points = p;
      proximity     .init  ( points );
      w             .resize( points.size() );
      dims          .resize( points.size() );
      dim_probs     .resize( points.size() );
      half_dim_probs.resize( points.size() );
      bdry_probs    .resize( points.size() );
      thicknesses   .resize( points.size() );
      sum_half_dim_probs.resize( points.size() );
      if ( points.empty() ) return;
      Point lo = points[ 0 ];
      Point hi = points[ 0 ];
      for ( const auto& q : points )
        {
          lo = lo.inf( q );
          hi = hi.sup( q );
        }
      domain = Domain( lo, hi );
    }

    template <typename T, T... S, typename F>
    constexpr void for_sequence(std::integer_sequence<T, S...>, F f) {
      (static_cast<void>(f(std::integral_constant<T, S>{})), ...);
    }
    
    template<auto n, typename F>
    constexpr void for_sequence(F f) {
      for_sequence(std::make_integer_sequence<decltype(n), n>{}, f);
    }

    // Check parallelism, return the number of computation threads, or
    // 1 if sequential, or 0 if some error.
    int checkParallelism()
    {
#ifdef WITH_OPENMP
      std::array< int, 512> counter; 
      std::array< int, 512> cnt_max;
      counter.fill( 0 );
      cnt_max.fill( 0 );
#pragma omp parallel
      {
	auto n = omp_get_thread_num();
	auto m = omp_get_num_threads();
	counter[ n ] = n;
	cnt_max[ n ] = m;	
      }
      bool ok = true;
      for ( auto n = 0; n < cnt_max[ 0 ]; n++ )
	if ( counter[ n ] != n || cnt_max[ n ] != cnt_max[ 0 ] )
	  ok = false;
      return ok ? cnt_max[ 0 ] : 0;
#else // WITH_OPENMP
      return 1;
#endif
    }
    
    /// Analyzes the local topology and geometry of each point, within
    /// a neighborhood of distance r.
    ///
    /// @param r the radius of analysis
    ///
    /// @param cc if true, keep only the connected component
    /// containing the point of evaluation.
    void analyze( double r, bool cc = false )
    {
      int nb_total = points.size();
      // Prepare sumation of half dim probabilities.
      std::vector< double > zeros( 2*(dim+1), 0.0 );
      for ( std::size_t i = 0; i < points.size(); i++ )
        sum_half_dim_probs[ i ] = zeros;
#ifdef WITH_OPENMP
      // Process each point
      int nb_threads = checkParallelism();
      trace.info() << "Parallel processing of all points with #threads="
                   << nb_threads << ".\n";
      std::vector< std::vector< std::size_t > > all_indices( points.size() );
#pragma omp parallel for schedule(dynamic)
      for ( std::size_t i = 0; i < points.size(); i++ )
        {
          Point p = points[ i ];
          all_indices[ i ] = proximity.pointsInBall( p, r );
          const auto& indices = all_indices[ i ];
          std::vector<Point> V( indices.size() );
          for ( auto k = 0; k < indices.size(); k++ )
            V[ k ] = proximity.position( indices[ k ] );
          if ( cc ) keepConnectedComponent( V, p );
          std::vector< typename Projector::Measure > M(dim+1);
          for_sequence< dim+1 >( [&](auto k) {
            M[ k ] = P.template measure<k>( p, V, r );
          });
          for ( auto k = 0; k <= dim; k++ )
            w[ i ][ k ] = M[ k ].w;
          // const auto feat     = P.features( M );
          half_dim_probs[ i ] = P.halfDimensions( M );
          dim_probs     [ i ] = P.dimensions( half_dim_probs[ i ] );
          dims          [ i ] = P.argmax( dim_probs[ i ], 0 );
          const auto    k     = dims[ i ]; // chosen dimension
          const auto&   Q     = half_dim_probs[ i ];
          thicknesses   [ i ] = P.thickness( k, M );
          bdry_probs    [ i ] = Q[2*k]>=Q[2*k+1] ? 1.0 : Q[2*k] / Q[2*k+1];
        }
      trace.info() << "Sequential computation of summed measures.\n";
      for ( std::size_t i = 0; i < all_indices.size(); i++ )
        // sum the half dim probabilities to each neighbor.
        for ( auto j : all_indices[ i ] )
          for ( auto k = 0; k < half_dim_probs[ i ].size(); k++ )
            sum_half_dim_probs[ j ][ k ] += half_dim_probs[ i ][ k ];
      
#else // WITH_OPENMP
      // Process each point
      for ( std::size_t i = 0; i < points.size(); i++ )
        {
          if ( i % 1000 == 0 )
            trace.progressBar( (double) i, (double) nb_total );
          Point p = points[ i ];
          auto indices = proximity.pointsInBall( p, r );
          std::vector<Point> V( indices.size() );
          for ( auto k = 0; k < indices.size(); k++ )
            V[ k ] = proximity.position( indices[ k ] );
          if ( cc ) keepConnectedComponent( V, p );
          std::vector< typename Projector::Measure > M(dim+1);
          for_sequence< dim+1 >( [&](auto k) {
            M[ k ] = P.template measure<k>( p, V, r );
          });
          for ( auto k = 0; k <= dim; k++ )
            w[ i ][ k ] = M[ k ].w;
          // const auto feat     = P.features( M );
          half_dim_probs[ i ] = P.halfDimensions( M );
          dim_probs     [ i ] = P.dimensions( half_dim_probs[ i ] );
          dims          [ i ] = P.argmax( dim_probs[ i ], 0 );
          const auto    k     = dims[ i ]; // chosen dimension
          const auto&   Q     = half_dim_probs[ i ];
          thicknesses   [ i ] = P.thickness( k, M );
          bdry_probs    [ i ] = Q[2*k]>=Q[2*k+1] ? 1.0 : Q[2*k] / Q[2*k+1];
          // sum the half dim probabilities to each neighbor.
          for ( auto j : indices )
            for ( auto k = 0; k < half_dim_probs[ i ].size(); k++ )
              sum_half_dim_probs[ j ][ k ] += half_dim_probs[ i ][ k ];
        }
#endif
      
      // Normalize sums of half dim probabilities.
      for ( std::size_t i = 0; i < points.size(); i++ )
        {
          if ( i % 1000 == 0 )
            trace.progressBar( (double) i, (double) nb_total );
          double sum = 0.0;
          for ( auto k = 0; k < sum_half_dim_probs[ i ].size(); k++ )
            sum += sum_half_dim_probs[ i ][ k ];
          for ( auto k = 0; k < sum_half_dim_probs[ i ].size(); k++ )
            sum_half_dim_probs[ i ][ k ] /= sum;
        }
    }

    
    /// @return a pair (V,E) where V are the eigen vectors in columns,
    /// and E are the eigenvalues, sorted from smallest to highest,
    /// which represent the PCA covariance matrix of the data around
    /// the given point.
    ///
    /// @param idx the point index
    /// @param r the radius of the neighborhood used to reorient the vector (uses PCA).
    /// @param I if non empty, only look points whose index belongs to this set
    std::pair< RealTensor, RealVector >
    getPCAEigenDecomposition( int idx, double r,
                              const std::set<Index>& I = std::set<Index>() ) const
    {
      Point p = proximity.position( idx );
      auto indices = proximity.pointsInBall( p, r );
      std::vector<RealVector> X;
      X.reserve( indices.size() );
      for ( auto k = 0; k < indices.size(); k++ )
        {
          if ( ! I.empty() && I.count( indices[ k ] ) == 0 )
            continue;
          Point q = proximity.position( indices[ k ] );
          RealVector x;
          for ( auto i = 0; i < dim; i++ )
            x[ i ] = double( q[ i ] );
          X.push_back( x );
        }
      PCA pca( KernelUniform(), p );
      for ( auto x : X ) pca.add( x );
      RealTensor Cov = pca.covariance();
      return pca.decomposition( Cov );
    }

    /// @return the estimated PCA tangent direction around the given
    /// point
    ///
    /// @param idx the point index
    /// @param r the radius of the neighborhood used to reorient the vector (uses PCA).
    /// @param I if non empty, only look points whose index belongs to this set
    RealVector getPCATangent1D( int idx, double r,
                                const std::set<Index>& I = std::set<Index>() ) const
    {
      auto   V_L = getPCAEigenDecomposition( idx, r, I );
      // Make tangent orientation random
      return ( rand() % 2 == 0 )
        ? -V_L.first.column( dim - 1 )
        :  V_L.first.column( dim - 1 );
    }

    /// @return the estimated PCA normal direction around the given point
    ///
    /// @param idx the point index
    /// @param r the radius of the neighborhood used to reorient the vector (uses PCA).
    /// @param I if non empty, only look points whose index belongs to this set
    RealVector getPCANormal( int idx, double r,
                             const std::set<Index>& I = std::set<Index>() ) const
    {
      auto   V_L = getPCAEigenDecomposition( idx, r, I );
      // Make normal orientation random
      return ( rand() % 2 == 0 )
        ? -V_L.first.column( 0 )
        :  V_L.first.column( 0 );
    }
    
    /// @return the estimated tangent direction of the given point using its
    /// geometric projections.
    ///
    /// @param idx the point index (the point should have an estimated dimension of 1)
    /// @param r the radius of the neighborhood used to compute and reorient the vector.
    /// @param I if non empty, only look points whose index belongs to this set
    RealVector getTangent1D( int idx, double r,
                             const std::set<Index>& I = std::set<Index>() ) const
    {
      Point p       = proximity.position( idx );
      auto  indices = proximity.pointsInBall( p, r );
      std::vector<Point> V;
      V.reserve( indices.size() );
      for ( auto k = 0; k < indices.size(); k++ )
        {
          if ( ! I.empty() && I.count( indices[ k ] ) == 0 )
            continue;
          V.push_back( proximity.position( indices[ k ] ) );
        }
      auto M     = P.template measure<1>( p, V, r );
      auto T     = M.coordinates;
      auto T_pca = getPCATangent1D( idx, r, I );
      RealVector R;
      // coordinates are in reverse order.
      for ( auto i = 0; i < dim; i++ )
        R[ i ] = T_pca[ i ] >= 0.0 ? T[ dim-i-1 ] : -T[ dim-i-1 ];
      return R.getNormalized();
    }

    
    /// @return the estimated normal direction of the given point using its
    /// geometric projections.
    ///
    /// @param idx the point index (the point should have an estimated dimension of dim-1)
    /// @param r the radius of the neighborhood used to compute and reorient the vector.
    /// @param I if non empty, only look points whose index belongs to this set
    RealVector getNormal( int idx, double r,
                          const std::set<Index>& I = std::set<Index>() ) const
    {
      Point p       = proximity.position( idx );
      auto  indices = proximity.pointsInBall( p, r );
      std::vector<Point> V;
      V.reserve( indices.size() );
      for ( auto k = 0; k < indices.size(); k++ )
        {
          if ( ! I.empty() && I.count( indices[ k ] ) == 0 )
            continue;
          V.push_back( proximity.position( indices[ k ] ) );
        }
      auto M     = P.template measure<dim-1>( p, V, r );
      auto N     = M.coordinates;
      auto N_pca = getPCANormal( idx, r, I );
      RealVector R;
      // RealVector rp;
      // coordinates are in correct order.
      for ( auto i = 0; i < dim; i++ )
        {
          R [ i ] = N_pca[ i ] >= 0.0 ? N[ i ] : -N[ i ];
          //rp[ i ] = double( p[ i ] );
        }
      // Make normals point to infinite.
      // return ( rp.dot( R ) < 0.0 ) ? -R : R;
      // Make normal orientation random
      return R.getNormalized();
    }
    
    
    /// Lower the dimension of boundaries that are not in the vicinity
    /// of full dimensional elements.
    void filterBoundaries( double r )
    {
      std::vector< int >    new_dims       = dims;
      std::vector< double > new_bdry_probs = bdry_probs;
      std::size_t nb_decreased = 0;
      int nb       = 0;
      int nb_total = points.size();
      for ( auto j = 0; j < points.size(); j++ )
        {
          if ( j % 1000 == 0 ) trace.progressBar( (double) j, (double) nb_total );
          const Point p = points[ j ];
          const auto  d = dims  [ j ];
          if ( ( bdry_probs[ j ] > 0.5 )
               && ( d > 1 )
               && ( P.argmax( dim_probs[ j ], 1 ) == d-1 ) )
            {
              auto indices  = proximity.pointsInBall( p, r );
              std::size_t nbf = 0;
              for ( auto i : indices )
                if ( dims[ i ] == d )
                  nbf += bdry_probs[ i ] < 0.5 ? 1 : 0;
              if ( 2 * nbf < indices.size() )
                {
                  new_dims      [ j ] -= 1;
                  new_bdry_probs[ j ]  = 0.0;
                  nb_decreased += 1;
                }
            }
        }
      std::cout << nb_decreased << "/" << points.size()
                << " have been decreased to lower dimension.\n";
      dims       = new_dims;
      bdry_probs = new_bdry_probs;
    }

    /// Upper the dimension of interiors that are isolated
    void filterInteriors( double r )
    {
      std::vector< int >    new_dims       = dims;
      std::vector< double > new_bdry_probs = bdry_probs;
      std::size_t nb_increased = 0;
      int nb       = 0;
      int nb_total = points.size();
      for ( auto j = 0; j < points.size(); j++ )
        {
          if ( j % 1000 == 0 ) trace.progressBar( (double) j, (double) nb_total );
          const Point p = points[ j ];
          const auto  d = dims  [ j ];
          if ( ( bdry_probs[ j ] < 0.1 )
               && ( d < dim )
               && ( P.argmax( dim_probs[ j ], 1 ) == d+1 ) )
            {
              auto indices  = proximity.pointsInBall( p, r );
              std::size_t nbf = 0;
              for ( auto i : indices )
                if ( dims[ i ] == d )
                  nbf += 1;
              if ( 2 * nbf < indices.size() )
                {
                  new_dims      [ j ] += 1;
                  new_bdry_probs[ j ]  = 1.0;
                  nb_increased += 1;
                }
            }
        }
      std::cout << nb_increased << "/" << points.size()
                << " have been increased to upper dimension.\n";
      dims       = new_dims;
      bdry_probs = new_bdry_probs;
    }

    void fixIntAnomalies()
    {
      int nb_increased = 0;
      for ( auto i = 0; i < points.size(); i++ )
        {
          int    k  = dims[ i ];
          if ( k == dim ) continue;
          double a = intAnomaly( i, k );
          if ( a > 1e-8 )
            {
              double ap = bdryAnomaly( i, k+1 );
              if ( ap < a )
                {
                  dims      [ i ] = k+1;
                  bdry_probs[ i ] = 1.0;
                  nb_increased   += 1;
                }
            }
        }
      std::cout << nb_increased << "/" << points.size()
                << " have been increased to upper dimension.\n";
    }
    void fixBdryAnomalies()
    {
      int nb_decreased = 0;
      for ( auto i = 0; i < points.size(); i++ )
        {
          int    k  = dims[ i ];
          if ( k == 0 ) continue;
          double a = bdryAnomaly( i, k );
          if ( a > 1e-8 )
            {
              double ap = intAnomaly( i, k-1 );
              if ( ap < a )
                {
                  dims      [ i ] = k-1;
                  bdry_probs[ i ] = 0.0;
                  nb_decreased   += 1;
                }
            }
        }
      std::cout << nb_decreased << "/" << points.size()
                << " have been decreased to lower dimension.\n";
    }
    
    std::vector<int>    getDim() const          { return dims; }
    std::vector<double> getBoundaryProb() const { return bdry_probs; }
    std::vector<double> getThickness() const    { return thicknesses; }
    
    std::vector<double> getW( int k ) const
    {
      std::vector<double> wk( points.size() );
      for ( auto i = 0; i < points.size(); i++ )
        wk[ i ] = w[ i ][ k ];
      return wk;
    }

    std::vector<double> getDimProb( int k ) const
    {
      std::vector<double> p( points.size() );
      for ( auto i = 0; i < points.size(); i++ )
        p[ i ] = dim_probs[ i ][ k ];
      return p;
    }
    std::vector<double> getHalfDimProb( int k ) const
    {
      std::vector<double> p( points.size() );
      for ( auto i = 0; i < points.size(); i++ )
        p[ i ] = half_dim_probs[ i ][ k ];
      return p;
    }
    std::vector<double> getSumHalfDimProb( int k ) const
    {
      std::vector<double> p( points.size() );
      for ( auto i = 0; i < points.size(); i++ )
        p[ i ] = sum_half_dim_probs[ i ][ k ];
      return p;
    }

    /// @param i the index of the point
    /// @param k the sought dimension for the boundary anomaly
    /// @return the associated boundary anomaly (or 0 if none detected).
    double bdryAnomaly( int i, int k ) const
    {
      if ( k <= 0 || k > dim ) return 0.0;
      return ( sum_half_dim_probs[i][2*k] > sum_half_dim_probs[i][2*k+1] )
        ? ( ( sum_half_dim_probs[i][2*k] - sum_half_dim_probs[i][2*k+1] )
            / ( sum_half_dim_probs[i][2*k] + sum_half_dim_probs[i][2*k+1] ) )
        : 0.0;
    }

    /// @param i the index of the point
    /// @param k the sought dimension for the interior anomaly
    /// @return the associated interior anomaly (or 0 if none detected).
    double intAnomaly( int i, int k ) const
    {
      if ( k < 0 || k >= dim ) return 0.0;
      if ( half_dim_probs[i][2*k] > half_dim_probs[i][2*k+1] ) return 0.0;
      double pk  = sum_half_dim_probs[i][2*k] + sum_half_dim_probs[i][2*k+1];
      double pkp = sum_half_dim_probs[i][2*k+2] + sum_half_dim_probs[i][2*k+3];
      return ( pkp > pk ) ? ( pkp - pk ) / ( pkp + pk ) : 0.0;
    }
    std::vector<double> getBdryAnomalies() const
    {
      std::vector<double> p( points.size() );
      for ( auto i = 0; i < points.size(); i++ )
        p[ i ] = bdryAnomaly( i, dims[ i ] );
      return p;
    }
    std::vector<double> getIntAnomalies() const
    {
      std::vector<double> p( points.size() );
      for ( auto i = 0; i < points.size(); i++ )
        p[ i ] = intAnomaly( i, dims[ i ] );
      return p;
    }

    std::set<Index> select( Dimension k,
                            double lower_bdry, double upper_bdry,
                            double lower_thickness, double upper_thickness ) const
    {
      std::set<Index> I;
      for ( auto i = 0; i < points.size(); i++ )
        if ( ( dims[ i ] == k )
             && ( lower_bdry <= bdry_probs[ i ] )
             && ( bdry_probs[ i ] <= upper_bdry )
             && ( lower_thickness <= thicknesses[ i ] )
             && ( thicknesses[ i ] <= upper_thickness ) )
          I.insert( i );
      return I;
    }

    std::vector<Point>
    getPoints( const std::set<Index>& I ) const
    {
      std::vector<Point> P;
      P.reserve( I.size() );
      for ( auto i : I )
        P.push_back( points[ i ] );
      return P;
    }

    std::vector< RealVector >
    getTangents1D( const std::set<Index>& I, double r ) const
    {
      std::vector< RealVector > T;
      T.reserve( I.size() );
      for ( auto i : I )
        T.push_back( getTangent1D( i, r, I ) );
      return T;
    }

    std::vector< RealVector >
    getPCATangents1D( const std::set<Index>& I, double r ) const
    {
      std::vector< RealVector > T;
      T.reserve( I.size() );
      for ( auto i : I )
        T.push_back( getPCATangent1D( i, r, I ) );
      return T;
    }

    std::vector< RealVector >
    getNormals( const std::set<Index>& I, double r ) const
    {
      std::vector< RealVector > N;
      N.reserve( I.size() );
      for ( auto i : I )
        N.push_back( getNormal( i, r, I ) );
      return N;
    }

    std::vector< RealVector >
    getPCANormals( const std::set<Index>& I, double r ) const
    {
      std::vector< RealVector > N;
      N.reserve( I.size() );
      for ( auto i : I )
        N.push_back( getPCANormal( i, r, I ) );
      return N;
    }

    bool
    keepConnectedComponent( std::vector< Point >& V, Point p ) const
    {
      // typedef DGtal::DigitalSetBySTLVector< Domain > DigitalSet;
      typedef DGtal::DigitalSetBySTLSet< Domain >    DigitalSet;
      typedef Object<DT, DigitalSet>                 ObjectType;
      DigitalSet S( domain );
      S.insertNew( V.cbegin(), V.cend() );
      ObjectType O( dt, S );
      std::vector< ObjectType > objects;
      std::back_insert_iterator< std::vector< ObjectType > > it( objects );
      const auto nb_cc = O.writeComponents( it );
      if ( nb_cc <= 1 ) return true;
      for ( const auto& obj : objects )
        {
          const auto& oSet = obj.pointSet();
          const auto  itp  = oSet.find( p );
          if ( itp != oSet.end() )
            {
              V = std::vector< Point >( oSet.begin(), oSet.end() );
              return true;
            }
        }
      std::cerr << "[keepConnectedComponent] point " << p
                << " not found in its neighborhood.\n";
      return false;
    }
  }; // DimAnalyzer

} // namespace DGtal
  
