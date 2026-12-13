#include <iostream>
#include <vector>
#include <array>
#include <utility>
#include <format>

#include "CLI11.hpp"

#include <DGtal/base/Common.h>
#include <DGtal/helpers/StdDefs.h>
#include <DGtal/helpers/Shortcuts.h>
#include <DGtal/helpers/ShortcutsGeometry.h>
#include <DGtal/shapes/SurfaceMesh.h>

#include "DGtal/io/writers/VolWriter.h"
#include "LinearKDTree.h"
#include "Projector.h"
#include "DimAnalyzer.h"

#include "polyscope/polyscope.h"
#include "polyscope/point_cloud.h"
#include "polyscope/surface_mesh.h"
#include "polyscope/volume_mesh.h"

using namespace DGtal;
using namespace Z3i;

// Using standard 3D digital space.
typedef Shortcuts<Z3i::KSpace>         SH3;
typedef ShortcutsGeometry<Z3i::KSpace> SHG3;
typedef SurfaceMesh< Z3i::RealPoint, Z3i::RealVector > SurfMesh;
typedef LinearKDTree< Point > KDTree;
KSpace K;
CountedPtr< SH3::BinaryImage > original_image;
CountedPtr< SH3::BinaryImage > binary_image;
polyscope::VolumeMesh*         psHexMesh;
std::vector< Point >           points;
KDTree                         proximity;

// API
float Radius    = 5.0;
bool  CheckBoundaries = false;
bool  CheckInteriors  = false;
bool  FixBdryAnomalies= true;
bool  FixIntAnomalies = true;
bool  Tangents        = false;
bool  Normals         = false;
bool  ConnectedComponent = false;

/// Register to polyscope the boundary surfels of a given binary image
/// \a bimage.
void registerDigitalSurface( CountedPtr< SH3::BinaryImage > bimage,
                             std::string name )
{
  auto params = SH3::defaultParameters() | SHG3::defaultParameters() |  SHG3::parametersGeometryEstimation();
  auto h=1.; //gridstep
  params( "closed", 1)("surfaceComponents", "All");
  auto K             = SH3::getKSpace( bimage );
  trace.beginBlock( "Extracting digital surface" );
  auto surface       = SH3::makeDigitalSurface( bimage, K, params );
  trace.endBlock();
  trace.beginBlock( "Make primal surface" );
  auto primalSurface = SH3::makePrimalSurfaceMesh(surface);
  trace.endBlock();
  trace.beginBlock( "Register surface in polyscope" );
  std::vector<std::vector<size_t>> faces;
  std::vector<RealPoint> positions;
  //Need to convert the faces
  for(size_t face= 0 ; face < primalSurface->nbFaces(); ++face)
    faces.push_back(primalSurface->incidentVertices( face ));
  //Recasting to vector of vertices
  positions = primalSurface->positions();
  // auto surfmesh = SurfMesh(positions.begin(),
  //                          positions.end(),
  //                          faces.begin(),
  //                          faces.end());
  auto primalSurf = polyscope::registerSurfaceMesh( name, positions, faces);
  trace.endBlock();
}

std::vector<Point>
registerVolumeHexMesh( CountedPtr< SH3::BinaryImage > volimage,
                       std::string name )
{
  trace.beginBlock("Creating polyscope HexMesh/Point Cloud");
  std::vector<Point>     volPoints;
  std::vector<RealPoint> vertexPos;
  std::vector<std::array<size_t,8>> hexIndices;
  std::vector<int> hexData;
  auto dom = volimage->domain();
  auto W = dom.upperBound() - dom.lowerBound() + Point::diagonal(1);
  auto WW = W + Point::diagonal(1); //for dual grid
  
  size_t cpt=0;
  unsigned char val;
  Point p;
  std::array<size_t,8> hex;
  for ( auto k = 0; k <= W[2]; ++k )
    for ( auto j = 0; j <= W[1]; ++j )
      for ( auto i = 0; i <= W[0]; ++i )
        {
          p   = Point(i,j,k);
          val = 0;
          if ( ( i < W[0] ) && ( j < W[1] ) && ( k < W[2] ) )
            val = (*volimage)(p);
          vertexPos.push_back(p+dom.lowerBound() -RealPoint::diagonal(0.5) );
          hex = { cpt, cpt +1 , cpt + 1 + WW[0] , cpt +WW[0] , cpt + WW[0]*WW[1], cpt +1 + WW[0]*WW[1], cpt + 1 + WW[0]*WW[1]+WW[0] , cpt + WW[0]*WW[1]+WW[0]};
          
          if (((i+1)< WW[0]) && ((j+1)< WW[1]) && ((k+1)< WW[2]) && (val != 0) )
            {
              hexData.push_back(val);
              hexIndices.push_back(hex);
              volPoints.push_back( p );
            }
          ++cpt;
        }
  psHexMesh = polyscope::registerHexMesh( name.c_str(), vertexPos, hexIndices);
  psHexMesh->addCellScalarQuantity("grey level values", hexData);
  trace.endBlock();
  return volPoints;
}


// template < Dimension dim, typename TEuclideanRing >
// struct Projection
// {
//   typedef PointVector< dim-1, TEuclideanRing > Proj1Point;
//   typedef PointVector< dim-2, TEuclideanRing > Proj2Point;

//   /// binomial coefficients as \binom{n}{k} = binom[n][k].
//   std::vector< std::vector< TEuclideanRing > > binom;

//   Projection()
//   {
//     init();
//   }

//   void init()
//   {
//     binom.resize( dim+1 );
//     for ( auto& v : binom )
//       v = std::vector< TEuclideanRing >( dim+1, 0 );
//     for ( auto i = 0; i <= dim; i++ )
//       binom[ i ][ 0 ] = 1;
//     for ( auto i = 1; i <= dim; i++ )
//       for ( auto j = 1; j <= i; j++ )
//         binom[ i ][ j ] = binom[ i-1 ][ j-1 ] + binom[ i-1 ][ j ];
//   }

//   double W1( Point p, const std::vector<Point>& V, double r )
//   {
//     double w = 0.0;
//     for ( Dimension i = 0; i < 3; i++ )
//       for ( Dimension j = i+1; j < 3; j++ )
//         {
//           auto Sij = project2( V, i, j );
//           w += Sij.size() * Sij.size();
//         }
//     return w / (r*r);
//   }
  
//   double W2( Point p, const std::vector<Point>& V, double r )
//   {
//     double w = 0.0;
//     for ( Dimension i = 0; i < 3; i++ )
//       {
//         auto Si = project1( V, i );
//         w += Si.size() * Si.size();
//       }
//     return w / (r*r*r*r);
//   }

//   double W3( Point p, const std::vector<Point>& V, double r )
//   {
//     double w  = V.size() * V.size();
//     double r3 = r*r*r;
//     return w / (r3*r3);
//   }

  
//   static
//   Proj1Point project1( Point p, Dimension i )
//   {
//     Proj1Point pp;
//     Dimension k = 0;
//     for ( auto j = 0; j < dim; j++ )
//       if ( j != i ) pp[ k++ ] = p[ j ];
//     return pp;
//   }

//   static
//   std::set< Proj1Point >
//   project1( const std::vector< Point >& points, Dimension i )
//   {
//     std::set< Proj1Point > S;
//     for ( auto p : points ) S.insert( project1( p, i ) );
//     return S;
//   }

//   static
//   Proj2Point project2( Point p, Integer i1, Integer i2 )
//   {
//     Proj2Point pp;
//     Dimension k = 0;
//     for ( auto j = 0; j < dim; j++ )
//       if ( j != i1 && j != i2 ) pp[ k++ ] = p[ j ];
//     return pp;
//   }

//   static
//   std::set< Proj2Point >
//   project2( const std::vector< Point >& points,
//             Integer i, Integer j )
//   {
//     std::set< Proj2Point > S;
//     for ( auto p : points ) S.insert( project2( p, i, j ) );
//     return S;
//   }

//   /// volume of ball (by recursive formula)
//   static
//   double omega( Dimension n )
//   {
//     if ( n == 0 ) return 1.0;
//     if ( n == 1 ) return 2.0;
//     return 2.0 * M_PI * omega( n-2 ) / n;
//   }
  
//   double W( int k, int m )
//   {
//     double v = omega( m );
//     return ( m <= k ) ? ( v * v * binom[k][m] ) : 0.0;
//   }

//   /// A function from [0,1] to [0,1], with f(0)=0, f(1)=1, f'(0)=f'(1)=0, f'(1/2)=v
//   static
//   double spline( double x, double v = 1.5 )
//   {
//     if ( x <= 0.0 ) return 0.0;
//     else if ( x >= 1.0 ) return 1.0;
//     else if ( x <= 0.5 ) return (4*v-8)*x*x*x + (6-2*v)*x*x;
//     else return (4*v-8)*pow(x-0.5, 3) + (6-4*v)*pow(x-0.5, 2) + v*(x-0.5) + 0.5;
//   }

//   static
//   int argmax( const std::vector<double>& w, int rank )
//   {
//     std::vector< int > I( w.size() );
//     std::iota( I.begin(), I.end(), 0 );
//     std::sort( I.begin(), I.end(), [&] (int i, int j) { return w[i]>w[j]; } );
//     return I[ rank ];
//   }
  
  
//   /// Probabilities
//   std::vector<double>
//   dimensions( const std::vector<double>& w )
//   {
//     std::vector<double> prob( w.size(), 1.0 );
//     double sum = 0.0;
//     for ( auto k = 0; k < w.size(); k++ )
//       {
//         prob[ k ] *= exp(k) * spline( sqrt( w[ k ] / W(k,k) ) );
//         for ( auto j = 1; j < k; j++ )
//           prob[ k ] *= spline( sqrt( w[ j ] / W(k-1,j) ) );
//         for ( auto j = k+1; j < w.size(); j++ )
//           prob[ k ] *= std::max( 0.0, 1.0 - spline( sqrt( w[ j ] / W(j,j) ) ) );
//         prob[ k ] = exp( prob[ k ] );
//         sum      += prob[ k ];
//       }
//     // std::cout << prob[0] << " " << prob[1] << " " << prob[2] << " " << prob[3] << "\n";
//     for ( auto k = 0; k < w.size(); k++ )
//       prob[ k ] /= sum;
//     return prob;
//   }
  
//   /// -1: unclassified
//   /// heuristic version
//   int dimension( const std::vector<double>& w,
//                  double boundary = 0.25, double negligible = 0.1 )
//   {
//     for ( auto k = 0; k < w.size(); k++ )
//       {
//         if ( w[ k ] >= boundary * W( k, k ) )
//           {
//             if ( k + 1 >= w.size() ) return k;
//             if ( w[ k+1 ] < negligible * W( k+1, k+1 ) )
//               {
//                 bool filled = true;
//                 for ( auto j = 1; j < k; j++ )
//                   if ( w[ j ] < W( k-1, j ) ) filled = false;
//                 if ( filled ) return k;
//               }
//             else if ( w[ k+1 ] < boundary * W( k+1, k+1 ) )
//               {
//                 bool filled = true;
//                 for ( auto j = 1; j < k; j++ )
//                   if ( w[ j ] <= 0.5 * W( k, j ) ) filled = false;
//                 if ( filled )
//                   return w[ k ] / W( k, k ) > negligible ? k+1 : k; // probably a boundary
//                 else
//                   return k;
//               }
//           }
//       }
//     return -1;
//   }
//   /// @return the probability that a zone is a boundary.
//   double boundary( int k, const std::vector<double>& w,
//                    double bdry = 0.25 )
//   {
//     if ( k < 0 ) return 0.0;
//     double W_kk = W(k,k);
//     if ( w[ k ] >= (1+bdry)/2.0*W_kk ) return 0.0;
//     if ( w[ k ] <= 0.5*bdry*W_kk ) return 1.0;
//     if ( w[ k ] >= bdry*W_kk )
//       return 1.0 - pow( (w[ k ] - bdry*W_kk) / W_kk, 2.0 );
//     return 1.0;
//     //return 1.0 - pow( (bdry*W_kk - w[ k ]) / W_kk, 4.0 );
//   }

//   double thickness( int k, const std::vector<double>& w )
//   {
//     if ( k < 0 ) return 0.0;
//     return w[ k ] / W( k, k );
//   }

//   std::tuple<int, double, double>
//   features( const std::vector<double>& w,
//             double bdry = 0.25, double negligible = 0.1 )
//   {
//     auto dims= dimensions( w );
//     int    k = argmax( dims, 0 );
//     // int    k = std::max_element( dims.cbegin(), dims.cend() ) - dims.cbegin();
//     // int    k = dimension( w, bdry, negligible );
//     double b = boundary ( k, w, bdry );
//     double t = thickness( k, w );
//     return std::make_tuple( k, b, t );
//   }

//   int classify( double w1, double w2, double w3,
//                 double boundary = 0.25, double negligible = 0.1 )
//   {
//     int ldim = 0; // dimension
//     int type = 0; // 0: weird, 1:unclear, 2:bdry, 3:full
//     // Dimension is 0 if w1 is small
//     if ( w1 < negligible * W(1,1) )
//       {
//         ldim = 0;
//         type = 3;
//       }
//     // Dimension is 1 if w1 is close to W(1,1) && w2 is small.
//     else if ( w2 < negligible * W(2,2) )
//       {
//         double full = W(1,1);
//         double bdry = W(1,1) * boundary;
//         double mid  = 0.5*(full+bdry);
//         ldim = 1;
//         type = w1 < bdry ? 1 : ( w1 < mid ) ? 2 : 3; 
//       }
//     // Dimension is 2 if w2 is close to W(2,2) && w3 is small.
//     else if ( w3 < negligible * W(3,3) )
//       {
//         double full = W(2,2);
//         double bdry = W(2,2) * boundary;
//         double mid  = 0.5*(full+bdry);
//         ldim = 2;
//         type = w2 < bdry ? 1 : ( w2 < mid ) ? 2 : 3;
//         if ( w1 < W(1,1) ) type = 0;
//       }
//     else
//       {
//         double full = W(3,3);
//         double bdry = W(3,3) * boundary;
//         double mid  = 0.5*(full+bdry);
//         ldim = 3;
//         type = w3 < bdry ? 1 : ( w3 < mid ) ? 2 : 3;
//         if ( w2 < W(2,2) ) type = 0;
//         if ( w1 < W(2,1) ) type = 0;
//       }
//     return ldim*4 + type;
//   }
    
// };


void doAnalysis()
{
  double r = Radius;
  if ( proximity.size() == 0 ) proximity.init( points );

  DimAnalyzer<3,int> DimA;
  DimA.init( points );
  DimA.analyze( r, ConnectedComponent );
  if ( CheckBoundaries  ) DimA.filterBoundaries( r );
  if ( CheckInteriors   ) DimA.filterInteriors ( r );
  if ( FixIntAnomalies  ) DimA.fixIntAnomalies (   );
  if ( FixBdryAnomalies ) DimA.fixBdryAnomalies(   );
  if ( Tangents )
    {
      auto I    = DimA.select( 1, 0.0, 0.25, 0.75, 1.25 );
      auto P    = DimA.getPoints( I );
      auto T    = DimA.getTangents1D( I, r );
      auto Tpca = DimA.getPCATangents1D( I, r );
      auto pc   = polyscope::registerPointCloud( "1D points", P );
      pc->addVectorQuantity( "Tangents (proj)", T );
      pc->addVectorQuantity( "Tangents (pca)" , Tpca );
    }
  if ( Normals )
    {
      auto I    = DimA.select( 2, 0.0, 0.25, 0.75, 1.25 );
      auto P    = DimA.getPoints( I );
      auto N    = DimA.getNormals( I, r );
      auto Npca = DimA.getPCANormals( I, r );
      auto pc   = polyscope::registerPointCloud( "2D points", P );
      pc->addVectorQuantity( "Normals (proj)", N );
      pc->addVectorQuantity( "Normals (pca)" , Npca );
    }
  
  psHexMesh->addCellScalarQuantity("W0", DimA.getW( 0 ) );
  psHexMesh->addCellScalarQuantity("W1", DimA.getW( 1 ) );
  psHexMesh->addCellScalarQuantity("W2", DimA.getW( 2 ) );
  psHexMesh->addCellScalarQuantity("W3", DimA.getW( 3 ) );
  psHexMesh->addCellScalarQuantity("Dim", DimA.getDim() );
  psHexMesh->addCellScalarQuantity("Dim0 (if int)", DimA.getHalfDimProb( 1 ) );
  psHexMesh->addCellScalarQuantity("Dim1 (if int)", DimA.getHalfDimProb( 3 ) );
  psHexMesh->addCellScalarQuantity("Dim2 (if int)", DimA.getHalfDimProb( 5 ) );
  psHexMesh->addCellScalarQuantity("Dim3 (if int)", DimA.getHalfDimProb( 7 ) );
  psHexMesh->addCellScalarQuantity("Dim0 (if bdry)", DimA.getHalfDimProb( 0 ) );
  psHexMesh->addCellScalarQuantity("Dim1 (if bdry)", DimA.getHalfDimProb( 2 ) );
  psHexMesh->addCellScalarQuantity("Dim2 (if bdry)", DimA.getHalfDimProb( 4 ) );
  psHexMesh->addCellScalarQuantity("Dim3 (if bdry)", DimA.getHalfDimProb( 6 ) );
  psHexMesh->addCellScalarQuantity("Dim0", DimA.getDimProb( 0 ) );
  psHexMesh->addCellScalarQuantity("Dim1", DimA.getDimProb( 1 ) );
  psHexMesh->addCellScalarQuantity("Dim2", DimA.getDimProb( 2 ) );
  psHexMesh->addCellScalarQuantity("Dim3", DimA.getDimProb( 3 ) );
  psHexMesh->addCellScalarQuantity("Boundary", DimA.getBoundaryProb() );
  psHexMesh->addCellScalarQuantity("Thickness", DimA.getThickness() );
  psHexMesh->addCellScalarQuantity("Sum Dim0 (if int)", DimA.getSumHalfDimProb( 1 ) );
  psHexMesh->addCellScalarQuantity("Sum Dim1 (if int)", DimA.getSumHalfDimProb( 3 ) );
  psHexMesh->addCellScalarQuantity("Sum Dim2 (if int)", DimA.getSumHalfDimProb( 5 ) );
  psHexMesh->addCellScalarQuantity("Sum Dim3 (if int)", DimA.getSumHalfDimProb( 7 ) );
  psHexMesh->addCellScalarQuantity("Sum Dim0 (if bdry)", DimA.getSumHalfDimProb( 0 ) );
  psHexMesh->addCellScalarQuantity("Sum Dim1 (if bdry)", DimA.getSumHalfDimProb( 2 ) );
  psHexMesh->addCellScalarQuantity("Sum Dim2 (if bdry)", DimA.getSumHalfDimProb( 4 ) );
  psHexMesh->addCellScalarQuantity("Sum Dim3 (if bdry)", DimA.getSumHalfDimProb( 6 ) );
  psHexMesh->addCellScalarQuantity("Anomalies (bdry)", DimA.getBdryAnomalies() );
  psHexMesh->addCellScalarQuantity("Anomalies (int)", DimA.getIntAnomalies() );
  
}

void doFixAnomalies()
{
  if ( points.empty() ) return;
  
}

// Polyscope GUI Callback
void mycallback()
{
  ImGui::SliderFloat( "Radius", &Radius, 0.0, 10.0 );
  ImGui::SameLine();
  ImGui::Checkbox( "Connex", &ConnectedComponent );
  
  if (ImGui::Button("Analyze"))
    doAnalysis();
  ImGui::SameLine();
  ImGui::Checkbox( "Validate boundaries", &CheckBoundaries );
  ImGui::SameLine();
  ImGui::Checkbox( "Validate interiors", &CheckInteriors );
  ImGui::Checkbox( "Fix bdry anomalies", &FixBdryAnomalies );
  ImGui::SameLine();
  ImGui::Checkbox( "Fix int anomalies", &FixIntAnomalies );
  ImGui::Checkbox( "Tangents", &Tangents );
  ImGui::SameLine();
  ImGui::Checkbox( "Normals", &Normals );
  
  // if (ImGui::Button("Reset"))
  //   {
  //     binary_image = CountedPtr< SH3::BinaryImage >( new SH3::BinaryImage( *original_image ) );
  //     //the_object = makeObjectFromImage( binary_image );
  //     //registerDigitalSurface( original_image, "Input surface" );  
  //     //registerDigitalSurface( binary_image, "Primal surface" );  
  //   }

  // if (ImGui::Button("Write VOL file"))
  //   {
  //     trace.beginBlock( "Output image VOL file" );
  //     // auto domain = binary_image->domain();
  //     const auto  size    = binary_image->extent();
  //     std::string volfile = "output.vol";
  //     trace.info() << "Outputting vol file <" << volfile << "> with size "
  //                  << size[0] << "x" << size[1] << "x" << size[2] << "\n";
  //     typedef std::function< unsigned char( bool ) > Converter;
  //     Converter f = [] (bool v) -> unsigned char { return v ? 255 : 0; };
  //     VolWriter<SH3::BinaryImage, Converter>::exportVol( volfile, *binary_image, true, f );
  //     trace.endBlock();
  //   }
}

void makeGolfSurface( CountedPtr< SH3::BinaryImage > image, double gradius )
{
  auto dom = image->domain();
  auto   W = dom.upperBound() - dom.lowerBound() + Point::diagonal(1);
  auto   C = ( dom.upperBound() + dom.lowerBound() ) / 2;
  int    R = int( ceil( gradius ) );
  double R2i= (gradius-0.5)*(gradius-0.5);
  double R2s= (gradius+0.5)*(gradius+0.5);
  Domain subdom( C - Point::diagonal(R), C + Point::diagonal(R) );
  for ( auto p : subdom )
    {
      double d2 = (p - C).squaredNorm();
      if ( R2i <= d2 && d2 <= R2s )
        image->setValue( p, true );
    }
  int r = (R+3) / 4;
  for ( int k = 0; k < 20;  )
    {
      Point p( rand() % W[0], rand() % W[1], rand() % W[2] );
      p += dom.lowerBound();
      std::cout << p << std::endl;
      if ( subdom.isInside( p ) )
        {
          k++;
          Domain ssubdom( p - Point::diagonal(r), p + Point::diagonal(r) );
          for ( auto q : ssubdom )
            if ( (q - p).squaredNorm() <= r*r )
              image->setValue( q, false );
        }
    }
}

// main program
int main( int argc, char* argv[] )
{
  polyscope::init();

  CLI::App    app{"Dimension analysis of volumes"};
  std::string filename;
  int         threshold_min = 0;
  int         threshold_max = 255;
  double      noise = 0.0;
  double      gradius = 0.0;
  app.add_option("-i,--input,1", filename, "Input VOL file")->required()->check(CLI::ExistingFile);
  app.add_option("-n,--noise,1", noise, "Add Kanungo noise in input" );
  app.add_option("-m,--threshold_min,1", threshold_min, "Threshold min value (excluded)");
  app.add_option("-M,--threshold_max,1", threshold_max, "Threshold max value (included)");
  app.add_option("-G,--golf", gradius, "Add a surface golf sphere.");
  CLI11_PARSE(app,argc,argv);

  // Read voxel object and hands surfaces to polyscope
  auto params = SH3::defaultParameters()| SHG3::defaultParameters() | SHG3::parametersGeometryEstimation();
  params( "thresholdMin", threshold_min )( "thresholdMax", threshold_max );
  params( "noise", noise );
  original_image = SH3::makeBinaryImage(filename, params );
  if ( gradius > 0.0 ) makeGolfSurface( original_image, gradius );
  binary_image   = CountedPtr< SH3::BinaryImage >( new SH3::BinaryImage( *original_image ) );

  //Visualization
  // registerDigitalSurface( binary_image, "Primal surface" );
  points = registerVolumeHexMesh ( binary_image, "Volume" );
  // registerDigitalSurface( binary_image, "Thinned object" );

  // Check projector
  Projector< 4, int > projector;
  projector.displayW( std::cout );
  projector.displayWhalf( std::cout );
  projector.displayP( std::cout );
  projector.displayPhalf( std::cout );

  // Give the hand to polyscope
  polyscope::state::userCallback = mycallback;
  polyscope::show();
  return 0;
}
