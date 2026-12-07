#include "STOLAS.hpp"

std::ifstream Ninfile;
const std::string zetainfileprefix = sdatadir + "/" + model + "/zeta_";

// input files are stored in subdirectories: <sdatadir>/<model>/Nfile/, <sdatadir>/<model>/logwfile/
const std::string Ninfileprefix = sdatadir + "/" + model + "/Nfile/Nmap_";
const std::string logwinfileprefix = sdatadir + "/" + model + "/logwfile/logw_";
// recentered compaction profiles go to <sdatadir>/<model>/cmpfile_recenter/
const std::string cmprecenterprefix = sdatadir + "/" + model + "/cmpfile_recenter/compaction_";

// compaction() recentered on the mu2 (= -lap zeta) peak near the origin.
// Ndata: zeta = N - <N>. ln W is read from the logw file saved by STOLAS.
void compaction_recenter(std::array<double,NLnoiseAll>& Ndata, int noisefiledirNo, double logw) {
  prbfile.open(prbfileprefix + std::string("_recenter.dat"), std::ios::app);
  cmpfile.open(cmprecenterprefix + SimFileName(noisefiledirNo, 0) + std::string("_recenter.dat"));
  if (cmpfile.fail()) std::cout << "cmpfile fail: mkdir " << sdatadir + "/" + model + "/cmpfile_recenter" << std::endl;
  prbfile << std::setprecision(10);
  cmpfile << std::setprecision(10);

  double dr = 1;

  // center: mu2 peak
  int xmax = 0, ymax = 0, zmax = 0;
  {
    constexpr int centerSearchRadius = 1; // lattice units; tune to taste
    double bestVal = -LatticeLaplacianAt(Ndata, 0, 0, 0);
    for (int dx = -centerSearchRadius; dx <= centerSearchRadius; dx++) {
      int nx = ((dx % NLnoise) + NLnoise) % NLnoise;
      for (int dy = -centerSearchRadius; dy <= centerSearchRadius; dy++) {
        int ny = ((dy % NLnoise) + NLnoise) % NLnoise;
        for (int dz = -centerSearchRadius; dz <= centerSearchRadius; dz++) {
          int nz = ((dz % NLnoise) + NLnoise) % NLnoise;
          double val = -LatticeLaplacianAt(Ndata, nx, ny, nz);
          if (val > bestVal) {
            bestVal = val;
            xmax = dx; ymax = dy; zmax = dz;
          }
        }
      }
    }
  }

  // radial profile
  for (size_t i=0; i<NLnoiseAll; i++) {
    if (!regionmask[i]) continue;
    int nx=i/NLnoise/NLnoise ,ny=(i%(NLnoise*NLnoise))/NLnoise, nz=i%NLnoise;

    // centering
    int nxt, nyt, nzt; // shifted index
    nxt = (nx<=NLnoise/2+xmax ? nx-xmax : nx-xmax-NLnoise);
    nyt = (ny<=NLnoise/2+ymax ? ny-ymax : ny-ymax-NLnoise);
    nzt = (nz<=NLnoise/2+zmax ? nz-zmax : nz-zmax-NLnoise);

    for (size_t ri=0; ri<NRprofile; ri++) {
      double norm = std::abs(sqrt(nxt*nxt+nyt*nyt+nzt*nzt)-ri);
      if (norm<=dr/2.) {
        zetar[0][ri]++;
        zetar[1][ri]+=Ndata[i];
        break;
      }
    }
  }
  for (size_t ri=0; ri<NRprofile; ri++) {
    zetar[1][ri] /= zetar[0][ri]; // average
  }

  // derivative zeta
  for (size_t ri=1; ri<NRprofile-1; ri++) {
    dzetar[ri] = (zetar[1][ri+1] - zetar[1][ri-1])/(2.*dr);
  }

  // compaction function
  double CompactionMax=0, CompactionInt=0, rmax=0, Rmax=0, IntTemp=0;
  bool Cnegative = false;
  for (size_t ri=0; ri<NRprofile; ri++) {
    double CompactionTemp = 2./3.*(1. - pow(1 + ri*dzetar[ri], 2));
    IntTemp += ri*ri*CompactionTemp*exp(3.*zetar[1][ri])*(1 + ri*dzetar[ri]);

    if (!Cnegative) {
      if (CompactionTemp < -0.2) {
	Cnegative = true;
      }

      if (CompactionMax<CompactionTemp) {
	CompactionMax = CompactionTemp;
	rmax = ri;
	Rmax = exp(zetar[1][ri])*ri;
	CompactionInt += IntTemp;
	IntTemp = 0;
      }
    }

    cmpfile << ri << ' ' << CompactionTemp << std::endl;
  }
  CompactionInt /= pow(Rmax, 3)/3.;
  if (slocal && rmax >= NRprofile-2) {
    std::cout << "Warning: r_max = " << rmax << " is at the edge of the evolved region (Rlocal = " << Rlocal << "). Increase Rlocal." << std::endl;
  }

  // peak curvature in lattice units: mu2hat = -lap(zeta_pk), k3hat^2 = lap^2(zeta_pk)/(-lap(zeta_pk))
  int ipk = (xmax+NLnoise)%NLnoise, jpk = (ymax+NLnoise)%NLnoise, kpk = (zmax+NLnoise)%NLnoise;
  double mu2hat = -LatticeLaplacianAt(Ndata, ipk, jpk, kpk);
  double k3hat2 = LatticeBiLaplacianAt(Ndata, ipk, jpk, kpk)/mu2hat;
  double k3hat = (k3hat2 >= 0 ? sqrt(k3hat2) : -sqrt(-k3hat2)); // signed if k3hat^2<0

  double kstar = 2.*M_PI*nbias/NLnoise; // bias wavenumber in lattice units
  double zetam = zetar[1][(size_t)rmax];

  // seed, mu2hat, k3hat, k_* r_m, zeta_m, Cbar_m, ln W
  prbfile << noisefiledirNo << ' ' << mu2hat << ' ' << k3hat << ' ' << kstar*rmax
  << ' ' << zetam << ' ' << CompactionInt << ' ' << logw << std::endl;
  prbfile.close();
  cmpfile.close();
  std::cout << "ExportCompactionFunction (recentered)" << std::endl;
}

int main(int argc, char* argv[])
{
  if (argc!=2) {
    std::cout << "Specify the noise file number correctly." << std::endl;
    return -1;
  }
  
  // ---------- start timer ----------
  struct timeval Nv;
  struct timezone Nz;
  double before, after;
  
  gettimeofday(&Nv, &Nz);
  before = (double)Nv.tv_sec + (double)Nv.tv_usec * 1.e-6;
  // --------------------------------------

  int noisefiledirNo = atoi(argv[1]);
  init_local_region();
  std::string NLfilename = std::to_string(NLnoise) + std::string("_") + std::to_string(NFIELDS) + std::string("_") + std::to_string(noisefiledirNo);
  std::string InterFileName = NLfilename + std::string("_") + std::to_string(0);
  std::string SigmaFileName = std::string("_") + std::to_string(int(calPzeta0));
  
  if (!slocal) {
    // full box: Nmap -> zeta
    std::cout << Ninfileprefix + InterFileName + SigmaFileName << std::endl;
    Ninfile.open(Ninfileprefix + InterFileName + SigmaFileName + std::string(".bin"), std::ios::binary);
    if (Ninfile.fail()) {
      std::cout << "Nfile fail" << std::endl;
      return -1;
    }
    Ninfile.read(reinterpret_cast<char*>(Ndata.data()), sizeof(double) * NLnoiseAll);

    double Naverage = BoxAverageN(Ndata);
    for (size_t n = 0; n < NLnoiseAll; n++) Ndata[n] -= Naverage;
  } else {
    // slocal: zeta on the cube [-Rlocal,Rlocal]^3 (save_zeta_local)
    std::cout << zetainfileprefix + InterFileName + SigmaFileName << std::endl;
    Ninfile.open(zetainfileprefix + InterFileName + SigmaFileName + std::string(".bin"), std::ios::binary);
    if (Ninfile.fail()) {
      std::cout << "zeta file fail" << std::endl;
      return -1;
    }
    static std::array<double,NZcubeAll> buffer;
    Ninfile.read(reinterpret_cast<char*>(buffer.data()), sizeof(double) * NZcubeAll);
    if (Ninfile.gcount() != (std::streamsize)(sizeof(double) * NZcubeAll)) {
      std::cout << "zeta file is too short (Rlocal is different?)" << std::endl;
      return -1;
    }

    Ndata.fill(std::numeric_limits<double>::quiet_NaN());
    int n = 0;
    for (int a = -Rlocal; a <= Rlocal; a++)
      for (int b = -Rlocal; b <= Rlocal; b++)
        for (int c = -Rlocal; c <= Rlocal; c++)
          Ndata[ZetaLatticeIndex(a, b, c)] = buffer[n++];
  }

  // ln W saved by STOLAS
  double logw = 0., seedtmp;
  std::ifstream logwinfile(logwinfileprefix + InterFileName + SigmaFileName + std::string(".dat"));
  if (!(logwinfile >> seedtmp >> logw)) std::cout << "logw file fail (ln W = 0)" << std::endl;

  // if(spower) spectrum(Ndata,noisefiledirNo);
  // mu2(Ndata, noisefiledirNo);
  // if(scompaction) compaction(Ndata,noisefiledirNo);
  compaction_recenter(Ndata,noisefiledirNo,logw);


  // ---------- stop timer ----------
  gettimeofday(&Nv, &Nz);
  after = (double)Nv.tv_sec + (double)Nv.tv_usec * 1.e-6;
  std::cout << after - before << " sec." << std::endl;
  std::cout << std::endl;
  // -------------------------------------
}
