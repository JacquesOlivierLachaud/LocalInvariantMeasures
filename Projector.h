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

/**
 * @file Projector.h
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
  struct Projector
  {
    typedef TInteger Integer;
    typedef PointVector< dim,   Integer > Point;
    typedef PointVector< dim-1, Integer > ProjPoint;

    /// Represents a m-dimensional geometric measure
    struct Measure {
      Dimension m; /// the dimension of the measure
      std::vector< double > coordinates; // normalized areas of projections (Plücker coordinates)
      double    w; /// the invariant as the sum of squared normalized areas
      
      /// Default constructor. The object is invalid.
      Measure() {}
      /// Constructor with dimension.
      Measure( Dimension some_m ) : m( some_m ), w( 0.0 ) {}
    };
    
    /// binomial coefficients as \binom{n}{k} = binom[n][k].
    std::vector< std::vector< Integer > > binom;
    /// volumes of m-ball from 0 to dim.
    std::vector< double >                 omega;

    /// ideal probability distribution for balls
    std::vector< std::vector< double > > p_ball;
    /// ideal probability distribution for half-balls
    std::vector< std::vector< double > > p_halfball;

    /// Default constructor.
    Projector()
    {
      init();
    }

    void init()
    {
      binom.resize( dim+1 );
      for ( auto& v : binom )
        v = std::vector< Integer >( dim+1, 0 );
      for ( auto i = 0; i <= dim; i++ )
        binom[ i ][ 0 ] = 1;
      for ( auto i = 1; i <= dim; i++ )
        for ( auto j = 1; j <= i; j++ )
          binom[ i ][ j ] = binom[ i-1 ][ j-1 ] + binom[ i-1 ][ j ];
      omega.resize( dim+1 );
      omega[ 0 ] = 1.0;
      omega[ 1 ] = 2.0;
      for ( auto i = 2; i <= dim; i++ )
        omega[ i ] = 2.0 * M_PI * omega[ i-2 ] / i;
      p_ball.resize( dim+1 );
      p_halfball.resize( dim+1 );
      for ( auto k = 0; k <= dim; k++ )
        {
          double sum_ball  = 0.0;
          double sum_hball = 0.0;
          for ( auto m = 0; m <= dim; m++ )
            {
              p_ball    [ k ].push_back( exp( m ) * W(k,m) ); 
              p_halfball[ k ].push_back( exp( m ) * Whalf(k,m) );
              sum_ball  += p_ball    [ k ].back();
              sum_hball += p_halfball[ k ].back();
            }
          for ( auto m = 0; m <= dim; m++ )
            {
              p_ball    [ k ][ m ] /= sum_ball;
              p_halfball[ k ][ m ] /= sum_hball;
            }
        }
    }

    /// The m-dimensional geometric invariant for k-balls embedded in arbitrary space R^n.
    /// @param k the dimension of the ball ( 0 <= m <= k <= dim).
    /// @param m the dimension of its projections ( 0 <= m <= k <= dim).
    double W( int k, int m ) const
    {
      if ( m > dim ) return -1.0; // invalid
      double v = omega[ m ];
      return ( m <= k ) ? ( v * v * binom[k][m] ) : 0.0;
    }

    /// The m-dimensional geometric invariant for half k-balls
    /// embedded in arbitrary space R^n.
    ///
    /// @param k the dimension of the ball ( 0 <= m <= k <= dim).
    /// @param m the dimension of its projections ( 0 <= m <= k <= dim).
    double Whalf( int k, int m ) const
    {
      if ( m > dim ) return -1.0; // invalid
      if ( k == 0 )  return m == 0 ? 1.0 : 0.0;  // a point has no boundary
      if ( k == 1 )  return m <= 1 ? 1.0 : 0.0;  // a point has no boundary
      if ( m == k )  return W( m, m ) / 4.0;
      if ( m > k )   return 0.0;
      double v = omega[ m ];
      return v * v * ( binom[k-1][m] + 0.25 * binom[k-1][m-1] );
    }

    /// m-dimensional measure of the given set of digital points V,
    /// where points are taken in a radius r of p.
    template < Dimension m >
    Measure measure( Point p, const std::vector<Point>& V, double r ) const
    {
      Measure M( m );
      auto axes = firstCombination( dim - m );
      bool next = true;
      double rm = pow( r, m );
      while ( next )
        {
          // for ( auto a : axes ) std::cout << " " << a;
          // std::cout << std::endl;
          const auto   piV  = project< m >( V, axes );
          // std::cout << "#pi(V)=" << piV.size() << std::endl;
          const double area = piV.size() / rm;
          M.coordinates.push_back( area );
          M.w += area*area;
          next = nextCombination( axes, dim );
        }
      return M;
    }

    /// m-dimensional measures of the given set of digital points V,
    /// where points are taken in a radius of p progressively increasing.
    /// V_sqdist must be sorted.
    template < Dimension m >
    std::vector< Measure >
    measures( Point p,
              const std::vector< std::pair< Point, double > >& V_sqdist,
              const std::vector<double>& sqradii ) const
    {
      std::vector< Measure > Ms( sqradii.size(), Measure( m ) );
      auto j = 0;
      for ( auto i = 0; i < Ms.size(); i++ )
        {
          std::vector< Point > V;
          V.reserve( V_sqdist.size() );
          // Extracts new points in ball.
          while ( j < V_sqdist.size()
                  && V_sqdist[ j ].second <= sqradii[ i ] )
            V.push_back( V_sqdist[ j++ ].first );
          // Compute measures for this ball.
          auto axes = firstCombination( dim - m );
          bool next = true;
          Measure& M = Ms[ i ];
          if ( i > 0 ) M = Ms[ i-1 ]; // start with previous sum.
          while ( next )
            {
              const auto   piV  = project< m >( V, axes );
              const double area = piV.size();
              M.coordinates.push_back( area );
              M.w += area*area;
              next = nextCombination( axes, dim );
            }
        }
      for ( auto i = 0; i < Ms.size(); i++ )
        {
          const double rm  = pow( sqradii[ i ], 0.5*m );
          const double rm2 = rm * rm;
          Measure& M = Ms[ i ];
          for ( auto& v : M.coordinates ) v /= rm;
          M.w /= rm2;
        }
      return Ms;
    }

    
    /// legacy
    /// @param M is a vector of 0,1,...,k measures
    std::vector<double>
    legacyDimensions( const std::vector<Measure>& M ) const
    {
      std::vector<double> prob( M.size(), 1.0 );
      double sum = 0.0;
      for ( auto k = 0; k < M.size(); k++ )
        {
          for ( auto j = 1; j < k; j++ )
            {
              double d = ( M[ j ].w - W( k, j ) ) / W( k, j );
              prob[ k ] *= exp( - j*d*d );
            }
          double d =
            ( M[ k ].w < 0.25 * W( k, k ) )
            ? ( 0.25 * W( k, k ) - M[ k ].w ) / ( 0.25 * W( k, k ) )
            : ( M[ k ].w > W( k, k ) ) ? ( M[ k ].w - W( k, k ) ) / W( k, k )
            : 0.0;
          prob[ k ] *= exp( - k*d*d );
          for ( auto j = k+1; j < M.size(); j++ )
            {
              double d = M[ j ].w / W( j, j );
              prob[ k ] *= exp( - j*d*d );
            }
          prob[ k ] = exp( prob[ k ] ) - 1.0;
          sum      += prob[ k ];
        }
      for ( auto k = 0; k < M.size(); k++ )
        prob[ k ] /= sum;
      return prob;
    }
    
    /// @param M is a vector of 0,1,...,k measures
    std::vector<double>
    dimensionsIfInterior( const std::vector<Measure>& M ) const
    {
      // Bhattacharyya or Hellinger distances are not great.
      // std::vector<double> prob( M.size(), 1.0 );
      // std::vector<double> q( M.size() );
      // double sum = 0.0;
      // for ( auto k = 0; k < M.size(); k++ )
      //   {
      //     q[ k ] = exp( k ) * M[ k ].w;
      //     sum   += q[ k ];
      //   }
      // for ( auto k = 0; k < M.size(); k++ )
      //   q[ k ] /= sum;
      // for ( auto k = 0; k < M.size(); k++ )
      //   {
      //     double d  = d_H( q, p_ball[ k ] );
      //     prob[ k ] = exp( -d*d );
      //   }
      std::vector<double> prob( M.size(), 1.0 );
      for ( auto k = 0; k < M.size(); k++ )
        {
          for ( auto j = 1; j < k; j++ )
            {
              double d = ( M[ j ].w - W( k, j ) ) / W( k, j );
              prob[ k ] *= exp( - j*d*d );
            }
          double d = ( M[ k ].w - W( k, k ) ) / W( k, k );
          prob[ k ] *= exp( - k*d*d );
          for ( auto j = k+1; j < M.size(); j++ )
            {
              double d = M[ j ].w / W( j, j );
              prob[ k ] *= exp( - j*d*d );
            }
        }
      return prob;
    }

    /// @param M is a vector of 0,1,...,k measures
    std::vector<double>
    dimensionsIfBoundary( const std::vector<Measure>& M ) const
    {
      // Bhattacharyya or Hellinger distances are not great.
      // std::vector<double> prob( M.size(), 1.0 );
      // std::vector<double> q( M.size() );
      // double sum = 0.0;
      // for ( auto k = 0; k < M.size(); k++ )
      //   {
      //     q[ k ] = exp( k ) * M[ k ].w;
      //     sum   += q[ k ];
      //   }
      // for ( auto k = 0; k < M.size(); k++ )
      //   q[ k ] /= sum;
      // for ( auto k = 0; k < M.size(); k++ )
      //   {
      //     double d  = d_H( q, p_halfball[ k ] );
      //     prob[ k ] = exp( -d*d );
      //   }
      std::vector<double> prob( M.size(), 1.0 );
      for ( auto k = 0; k < M.size(); k++ )
        {
          for ( auto j = 1; j < k; j++ )
            {
              double d = ( M[ j ].w - Whalf( k, j ) ) / Whalf( k, j );
              prob[ k ] *= exp( - j*d*d );
            }
          double d = ( M[ k ].w - Whalf( k, k ) ) / Whalf( k, k );
          prob[ k ] *= exp( - k*d*d );
          for ( auto j = k+1; j < M.size(); j++ )
            {
              double d = M[ j ].w / Whalf( j, j );
              prob[ k ] *= exp( - j*d*d );
            }
        }
      return prob;
    }

    // /// Not bad, but not better than comparing to bdry and int (especially for dim=1) 
    // /// @param M is a vector of 0,1,...,k measures
    // std::vector<double>
    // dimensionsBdryInt( const std::vector<Measure>& M )
    // {
    //   std::vector<double> prob( M.size(), 1.0 );
    //   for ( auto k = 0; k < M.size(); k++ )
    //     {
    //       for ( auto j = 1; j < k; j++ )
    //         {
    //           double d = ( M[ j ].w < Whalf( k, j ) )
    //             ? ( M[ j ].w - Whalf( k, j ) ) / Whalf( k, j )
    //             : ( M[ j ].w > W( k, j ) )
    //             ? ( M[ j ].w - W( k, j ) ) / W( k, j )
    //             : 0.0;
    //           prob[ k ] *= exp( - j*d*d );
    //         }
    //       double d = ( M[ k ].w < Whalf( k, k ) )
    //         ? ( M[ k ].w - Whalf( k, k ) ) / Whalf( k, k )
    //         : ( M[ k ].w > W( k, k ) )
    //         ? ( M[ k ].w - W( k, k ) ) / W( k, k )
    //         : 0.0;
    //       prob[ k ] *= exp( - k*d*d );
    //       for ( auto j = k+1; j < M.size(); j++ )
    //         {
    //           double d = M[ j ].w / Whalf( j, j );
    //           prob[ k ] *= exp( - j*d*d );
    //         }
    //     }
    //   return softargmax( prob );
    // }

    
    /// @param M is a vector of 0,1,...,k measures
    std::vector<double>
    halfDimensions( const std::vector<Measure>& M ) const
    {
      auto Pint  = dimensionsIfInterior( M );
      auto Pbdry = dimensionsIfBoundary( M );
      std::vector<double> prob( Pint.size() + Pbdry.size() );
      for ( auto i = 0; i < prob.size(); i++ )
        {
          double v  = ( i % 2 == 0 ) ? Pbdry[ i / 2 ] : Pint[ i / 2 ];
          prob[ i ] = v;
        }
      return softargmax( prob );
      // return sumargmax( prob );
    }

    /// Compute dimension probabilities from the half dimension probabilities.
    std::vector<double>
    dimensions( const std::vector<double>& half_dims ) const
    {
      std::vector<double> Q( half_dims.size() / 2 );
      for ( auto k = 0; k < Q.size(); k++ )
        Q[ k ] = half_dims[2*k] + half_dims[2*k+1];
      return Q;
    }
    
    /// @param M is a vector of 0,1,...,k measures
    /// @return the probability that a zone is a boundary.
    double boundary( int k, const std::vector<Measure>& M,
                     double bdry = 0.25 ) const
    {
      if ( k < 0 ) return 0.0;
      double W_kk = W(k,k);
      if ( M[ k ].w >= (1+bdry)/2.0*W_kk ) return 0.0;
      if ( M[ k ].w <= 0.5*bdry*W_kk ) return 1.0;
      if ( M[ k ].w >= bdry*W_kk )
        return 1.0 - pow( (M[ k ].w - bdry*W_kk) / W_kk, 2.0 );
      return 1.0;
    }

    double thickness( int k, const std::vector<Measure>& M ) const
    {
      if ( k < 0 ) return 0.0;
      return M[ k ].w / W( k, k );
    }

    // std::tuple<int, double, double>
    // features( const std::vector<Measure>& M,
    //           double bdry = 0.25 )
    // {
    //   // auto dims= dimensions( M );
    //   std::vector<double> P = halfDimensions( M );
    //   std::vector<double> Q( P.size() / 2 );
    //   for ( auto k = 0; k < Q.size(); k++ )
    //     Q[ k ] = P[2*k] + P[2*k+1];
    //   // auto Q = dimensionsBdryInt( M );
    //   int    k = argmax( Q, 0 );
    //   double b = P[2*k]>=P[2*k+1] ? 1.0 : P[2*k] / P[2*k+1];
    //   double t = thickness( k, M );
    //   return std::make_tuple( k, b, t );
    //   // auto dims= dimensions( M );
    //   // int    k = argmax( dims, 0 );
    //   // double b = boundary ( k, M, bdry );
    //   // double t = thickness( k, M );
    //   // return std::make_tuple( k, b, t );
    // }

    
    
    /// Projects a point \a p along dimension \a a.
    ///
    /// @param[in] p any digital point
    /// @param[in] a any dimension
    /// @return the digital point of dimension (d-1) with omitted a-th coordinate.
    static
    ProjPoint project1( const Point& p, Dimension a )
    {
      ProjPoint pp;
      Dimension j = 0;
      for ( Dimension i = 0; i < Point::dimension; i++ )
        if ( i != a ) pp[ j++ ] = p[ i ];
      return pp;
    }
  
    /// Projects the range of points \a p along dimension \a a.
    ///
    /// @param[in] p any range of digital points
    /// @param[in] a any dimension
    ///
    /// @return the range of digital points of dimension (d-1) with
    /// omitted a-th coordinate.
    ///
    /// @post the returned range has no duplicates.
    static
    std::vector< ProjPoint > project1( const std::vector< Point >& p, Dimension a )
    {
      std::vector< ProjPoint > pp( p.size() );
      for ( std::size_t i = 0; i < p.size(); i++ )
        pp[ i ] = project1( p[ i ], a );
      std::sort( pp.begin(), pp.end() );
      auto last = std::unique( pp.begin(), pp.end() );
      pp.erase( last, pp.end() );
      return pp;
    }

    /// axes must be a sorted array of indices.
    template < Dimension k >
    static
    std::vector< PointVector< k, Integer > >
    project( const std::vector< PointVector< dim, Integer > >& V,
             std::vector< Dimension > axes )
    {
      if constexpr ( k == 0 )
        {
          PointVector< 0, Integer > p = PointVector< 0, Integer >::zero;
          return V.empty() ? std::vector< PointVector< 0, Integer > > {}
            : std::vector< PointVector< 0, Integer > > { p };
        }
      else if constexpr ( k+1 > dim )  return V;
      else if constexpr ( k+1 == dim )
        {
          return project1( V, axes[ 0 ] );
        }
      else
        {
          Dimension  a  = axes.back();
          const std::vector< ProjPoint > Va = project1( V, a ); 
          axes.pop_back();
          return Projector<dim-1,Integer>::template project<k>( Va, axes );
        }
    }

    static
    std::vector<Dimension> firstCombination( Dimension k )
    {
      std::vector<Dimension> a( k );
      std::iota( a.begin(), a.end(), 0 );
      return a;
    }

    static 
    bool nextCombination( std::vector<Dimension>& a, Dimension n )
    {
      int k = a.size();
      for ( int i = k - 1; i >= 0; i-- )
        {
          if ( a[ i ] < n - k + i )
            {
              a[i]++;
              for ( int j = i + 1; j < k; j++ )
                a[j] = a[j - 1] + 1;
              return true;
            }
        }
      return false;
    }

    /// A function from [0,1] to [0,1], with f(0)=0, f(1)=1, f'(0)=f'(1)=0, f'(1/2)=v
    static
    double spline( double x, double v = 1.5 )
    {
      if ( x <= 0.0 ) return 0.0;
      else if ( x >= 1.0 ) return 1.0;
      else if ( x <= 0.5 ) return (4*v-8)*x*x*x + (6-2*v)*x*x;
      else return (4*v-8)*pow(x-0.5, 3) + (6-4*v)*pow(x-0.5, 2) + v*(x-0.5) + 0.5;
    }
    
    static
    int argmax( const std::vector<double>& w, int rank )
    {
      std::vector< int > I( w.size() );
      std::iota( I.begin(), I.end(), 0 );
      std::sort( I.begin(), I.end(), [&] (int i, int j) { return w[i]>w[j]; } );
      return I[ rank ];
    }

    static
    std::vector<double> softargmax( const std::vector<double>& M, double factor = 1.0 )
    {
      std::vector<double> S( M );
      double sum = 0.0;
      for ( auto i = 0; i < S.size(); i++ )
        {
          S[ i ] = exp( factor * S[ i ] ) - 1.0;
          sum   += S[ i ];
        }
      for ( auto i = 0; i < S.size(); i++ )
        S[ i ] /= sum;
      return S;
    }
    static
    std::vector<double> sumargmax( const std::vector<double>& M, double factor = 1.0 )
    {
      std::vector<double> S( M );
      double sum = 0.0;
      for ( auto i = 0; i < S.size(); i++ )
        {
          // S[ i ] = exp( factor * S[ i ] ) - 1.0;
          sum   += S[ i ];
        }
      for ( auto i = 0; i < S.size(); i++ )
        S[ i ] /= sum;
      return S;
    }
    
    void displayW( std::ostream& out ) const
    {
      out << "----- W_k,m ";
      for ( auto k = 0; k <= dim; k++ ) out << "------";
      out << "\n";
      out << "    m ";
      for ( auto k = 0; k <= dim; k++ )
        out << std::format("{:5}", k ) << " ";
      out << "\n";
      for ( auto k = 0; k <= dim; k++ )
        {
          out << "k" << std::format("{:4}", k );
          for ( auto m = 0; m <= dim; m++ )
            out << std::format("{:5.2f}", W(k,m) ) << " ";
          out << "\n";
        }
    }
    void displayWhalf( std::ostream& out ) const
    {
      out << "-- W1/2_k,m ";
      for ( auto k = 0; k <= dim; k++ ) out << "------";
      out << "\n";
      out << "    m ";
      for ( auto k = 0; k <= dim; k++ )
        out << std::format("{:5}", k ) << " ";
      out << "\n";
      for ( auto k = 0; k <= dim; k++ )
        {
          out << "k" << std::format("{:4}", k );
          for ( auto m = 0; m <= dim; m++ )
            out << std::format("{:5.2f}", Whalf(k,m) ) << " ";
          out << "\n";
        }
    }
    void displayP( std::ostream& out ) const
    {
      out << "----- P_k,m ";
      for ( auto k = 0; k <= dim; k++ ) out << "------";
      out << "\n";
      out << "    m ";
      for ( auto k = 0; k <= dim; k++ )
        out << std::format("{:5}", k ) << " ";
      out << "\n";
      for ( auto k = 0; k <= dim; k++ )
        {
          out << "k" << std::format("{:4}", k );
          for ( auto m = 0; m <= dim; m++ )
            out << std::format("{:5.2f}", p_ball[k][m] ) << " ";
          out << "\n";
        }
    }
    void displayPhalf( std::ostream& out ) const
    {
      out << "-- P1/2_k,m ";
      for ( auto k = 0; k <= dim; k++ ) out << "------";
      out << "\n";
      out << "    m ";
      for ( auto k = 0; k <= dim; k++ )
        out << std::format("{:5}", k ) << " ";
      out << "\n";
      for ( auto k = 0; k <= dim; k++ )
        {
          out << "k" << std::format("{:4}", k );
          for ( auto m = 0; m <= dim; m++ )
            out << std::format("{:5.2f}", p_halfball[k][m] ) << " ";
          out << "\n";
        }
    }

    /// Bhattacharyya coefficient
    static double BC( const std::vector< double >& p, const std::vector< double >& q )
    {
      double c = 0.0;
      for ( auto i = 0; i < p.size(); i++ )
        c += sqrt( p[i]*q[i] );
      return c;
    }
    
    /// Bhattacharyya distance (in 0,+oo)
    static double d_B( const std::vector< double >& p, const std::vector< double >& q )
    {
      return -log( BC( p, q ) );
    }

    /// Hellinger distance (in (0,1))
    static double d_H( const std::vector< double >& p, const std::vector< double >& q )
    {
      return sqrt( std::max( 0.0, 1.0 - BC( p, q ) ) );
    }
    
  }; // struct Projector

  // template < typename TInteger >
  // struct Projector<1, TInteger >
  // {
  //   typedef TInteger Integer;
  //   typedef PointVector< 1, Integer > Point;
  //   typedef PointVector< 1, Integer > ProjPoint;

  //   /// binomial coefficients as \binom{n}{k} = binom[n][k].
  //   std::vector< std::vector< Integer > > binom;
  //   // Projector< dim-1, Integer>            subprojector;
  //   /// Default constructor.
  //   Projector()
  //   {}

  //   /// Projects a point \a p along dimension \a a.
  //   ///
  //   /// @param[in] p any digital point
  //   /// @param[in] a any dimension
  //   /// @return the digital point of dimension (d-1) with omitted a-th coordinate.
  //   static
  //   ProjPoint project1( const Point& p, Dimension a )
  //   {
  //     return ProjPoint::zero;
  //   }
  
  //   /// Projects the range of points \a p along dimension \a a.
  //   ///
  //   /// @param[in] p any range of digital points
  //   /// @param[in] a any dimension
  //   ///
  //   /// @return the range of digital points of dimension (d-1) with
  //   /// omitted a-th coordinate.
  //   ///
  //   /// @post the returned range has no duplicates.
  //   static
  //   std::vector< ProjPoint > project1( const std::vector< Point >& p, Dimension a )
  //   {
  //     if ( ! p.empty() )
  //       return std::vector< ProjPoint > { ProjPoint::zero };
  //     else
  //       return std::vector< ProjPoint >();
  //   }

  //   /// axes must be a sorted array of indices.
  //   template < Dimension k >
  //   static
  //   std::vector< ProjPoint >
  //   project( const std::vector< Point >& V, std::vector< Dimension > axes )
  //   {
  //     return project1( V );
  //   }

  // }; // struct Projector
  
}  //  namespace DGtal

