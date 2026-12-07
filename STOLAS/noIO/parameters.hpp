#ifndef INCLUDED_parameters_hpp_
#define INCLUDED_parameters_hpp_

// double sigma = std::stod(std::getenv("SIGMA"));

// Parameters of STOLAS
const double sigma = 0.5;// //ksigma = 2pi sigma exp(N) / L, nsigma = sigma exp(N)
constexpr double dn = 1; // Thickness of nsigma sphere shell
constexpr int NLnoise = 64; // Box size L
constexpr int NLpower = 6;
constexpr double dN = 0.001;//*M_LN2; // e-folds step
constexpr double Nprec = 1e-7; // Precision of e-foldings
constexpr double dlogn = 0.1; // Width of bin in power spectrum
// constexpr double LL = 1.; // Box size L

double nsigmareset = 8.;
constexpr int aninum = 20; // dividing number for animation
constexpr bool EoI_noise = false; // Adding the noise until EoN
constexpr int MeanNumber = 0; // Number of averageing in each
constexpr int internumber = 0; // Number of zoom-in

// FFTW setup
constexpr bool splan = false;
constexpr bool FFTWwisdom = false;

// Outputs
constexpr bool sfield = false; // Output field
constexpr bool strajectory = false; // Output the trajectory
constexpr bool spower = false; // Output the power spectrum
constexpr bool sanimation = false; // Output the animation
constexpr bool sweight = true; // Output the weight
constexpr bool scompaction = true; // Output the compaction
constexpr bool szeta = true; // Output zeta on the cube [-Rlocal,Rlocal]^3
constexpr bool snoisemap = false; // Output the noisemap
constexpr bool susrlength = false; // Output the noisemap

constexpr bool slocal = true; // Evolve only the cube [-Rlocal,Rlocal]^3 and the even sublattice
constexpr int Rlocal = 15; // Half width of the cube

// Importance sampling
const double nbias = 16.; // wavenumber of the bias
const double Nbias = log(nbias/sigma); // Time of the bias
constexpr double dNbias = 0.1; // Variance of the bias
const double bias = 25.*sqrt(dNbias); // Amplitude of the bias

// Directory name of saved data, you can change after "make clean" in your terminal.
const std::string sdatadir = "data";

#endif
