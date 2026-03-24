void TestBuild(parameters *parm);
void Error(const string message);
void PolarPotential(double energy,lagrange *lag,nlpotential *v);
void Expand(state *st,lagrange *lag);
void Expand(state *st,lagrange *lag,cx_vec c);
void Expand(nlpotential *V,lagrange *lag);
void Write(vec r,cx_vec f,ofstream *file);
void Write(vec r,vec f,ofstream *file);
void Write(vec r,cx_mat f,ofstream *file);
double Absorption(state *st,nlpotential *v,double mass,lagrange *lag);
void Converge(nlpotential *v,const nlpotential *coup,int iter,lagrange *lag);
void ReadParameters(const char *fname,parameters *x);
int ReadPotentials(char *s,const char key[100],vector <optical> &pot,
                   ifstream *fp,int poins,int lagpoints,double radius);
void ReadParD(char *s,const char key[20], int *par);
void ReadParD(char *s,const char key[20], bool *par);
void ReadParF(char *s,const char key[20],double *par);
void ReadParS(char *s,const char key[20], char *par);
void ReadParStr(string s,const char key[20], string& par);
void PolarPotential(double energy,nlpotential *v);
void WriteDiagonal(vec r,cx_mat f,ofstream *file);
void elastic_cross(double k,cx_vec phase_shift,vec& cx,vec& theta,
		   double mass,double q1q2,vec& cxr);
int ReadPoles(vector <state>& overlaps,string file_in,string file_out);
void SetOverlaps(const cx_vec poles,vector <state>& overlaps,optical mean_field,
                 optical coupling,lagrange lag,cx_vec c);
complejo GreenFunction(double mass,double q1q2, nlpotential *potential,lagrange *lag,
                       lagrange *lag_i,cx_vec &c,cx_vec &c_i,state *st,state *st_i,double width);
complejo GreenFunction(double mass,double q1q2, nlpotential *potential,lagrange *lag,
                       lagrange *lag_i,cx_vec &c,cx_vec &c_i,state *st,state *st_i,cx_mat &gf,double width);
void GreenFunction(double mass,double q1q2, nlpotential *potential,lagrange *lag,
                    int l,double energy, cx_mat &gf,double width);
void SuperGreen(double mass,double q1q2, nlpotential *potential,lagrange *lag,
                    int l,double en, cx_mat &gf,double width, double rad_coul);
complejo GreenFunctionBound(double mass,double q1q2, nlpotential *potential,lagrange *lag,
                            lagrange *lag_i,cx_vec &c,cx_vec &c_i,state *st,state *st_i,cx_mat &Gmatrix,double width);
void GreenFunctionBound(double mass,double q1q2, nlpotential *potential,lagrange *lag,
                    int l,double energy, cx_mat &gf,double width);
void Expand_i(state *st,lagrange *lag,cx_vec c);
void LittleGl(double mass,double q1q2, nlpotential *potential,lagrange *lag,cx_mat &g,
              double energy,int l);
void LittleGl(double mass,double q1q2, nlpotential *potential,lagrange *lag,cx_mat &g,
              double energy,int l,const int test);
void Fictitium(parameters *parm);
double deltac(int l,double etac);
void  fcoul(vec& theta,cx_vec& fc,double etac,int pts,double k);
void LevelDensity(vector <state>& overlaps,ofstream *file);


void Gen_K_L(double q1q2, int A, int L, double E_proj, vector <state>& overlaps, cx_mat dU,
             nlpotential *V, parameters *parm,  cx_mat &K); 
complejo NumerovGreen(double mass,double q1q2, nlpotential *potential,lagrange *lag,
                      lagrange *lag_i,cx_vec &c,cx_vec &c_i,state *st,state *st_i);
void MultipoleDecomposition(cx_mat function,cx_mat m_function,int num_multipoles, lagrange *lag);
void GenerateSPWF(nlpotential* pot,state* st,parameters* parm,double mass,lagrange *lag);
complejo Wronskian(state *st,state *st_i);
void Wronskian(state *st,state *st_i,nlpotential *U,lagrange *lag,double mass,double k,cx_vec &W);
void Gen_K_L_composite(double q1q2, int A, int L, double E_proj, vector <state>& overlaps, cx_mat dU, nlpotential *V,
                       parameters *parm,  cx_mat &K);
void CompoundElasticTmatrix(nlpotential* v,nlpotential* v0,vector <state>& overlaps, cx_mat coupling,vector <complejo>& tmatrix,
                            double inelastic_threshold,int lmax,double energy,lagrange* lag,double q1q2,double mass);
complejo TmatrixIntegral(state *st1,state *st2,cx_mat coupling,lagrange *lag,int level);
void CompoundElastic(double k,vec& smatrix,vec& cx,vec& theta,
                     double mass,double q1q2);
complejo VolIntegral(nlpotential *V, lagrange *lag);
double SpectralFunction(state *st,state *st_i,cx_vec W,lagrange *lag);
double SpectralFunction(cx_mat Gmatrix,lagrange *lag);
void GFT(parameters* parm);
void SourceTerm(parameters* parm,lagrange* lag,nlpotential* V, cx_vec &source,state *hm);
void GetCoupling(parameters* parm,lagrange* lag,nlpotential* vcoupling, vector <state>& overlaps,cx_mat &source);
void HusseinMcVoy(parameters* parm,lagrange* lag,state *chi_p,state *chi_d,state *phi_d,state *hm);
void GreenFunctionLehmann(double e,vector <state>& overlaps, lagrange *lag,cx_mat &Gmatrix,double width);
void InvertDyson(double mass,double e,int l,cx_mat &Gmatrix,lagrange *lag,nlpotential *V);
void PolarizationPotential(double q1q2,double mass, int l, double energy, vector <state>& overlaps,
                       cx_mat dU, nlpotential *V, parameters *parm, lagrange *lag);
void PolarizationPotential(double mass,double q1q2,int l, double energy, nlpotential *Vstatic, nlpotential *Vpol, 
      nlpotential *coupling,parameters *parm, lagrange *lag, vector <state>& overlaps);
void SourcePrior(cx_vec &source,cx_vec &hm, state *f, state *g, state *u, nlpotential *v,nlpotential *vb, 
         nlpotential *va, int l,lagrange* lag,lagrange* lag_theta,parameters *parm);
complejo AngularCoupling(int lp, int ld, int l, double costheta, double costheta_d);
double ClebsGordan(float l1,float m1,float l2,float m2,float J,float M);
void SourcePriorFast(cx_vec &source,cx_vec &hm, state *f, state *g, state *u, nlpotential *v, 
int l,lagrange* lag,lagrange* lag_theta,parameters *parm);
double SumClebsh(float l1,float l2,float l3);
void Normalize(state *st,lagrange *lag);
void TestGreen(cx_mat &Hmatrix,lagrange *lag,cx_mat &Gmatrix,int points);
void KoningDelaroche(double E,double N,double Z,optical* V,bool neutron,lagrange* lag,
  int points,double radius);
complex<double>  Tmatrix(state *f, state *g, state *u, nlpotential *d_optical,nlpotential *vpn,nlpotential *vnn, 
int l,lagrange* lag,lagrange* lag_theta,int li,int lf,int K);
double AngularCoupling_2(int l1,int l2,int l3,int l4,int K,double coseno1,double coseno2,double coseno3);
double LevelDensity(cx_mat gf,double en,double mass,double q1q2,int l,double width,lagrange* lag);
void capture(parameters *parm);
void TalysInput(double *lmenos, double *lmas, double energy, parameters *parm, ofstream *fp, ofstream *fp2, ofstream *fp3, double s, int parity);
void YahfcInput(double *t_menos, double *t_mas, double energy, parameters *parm, ofstream *fp, double s, int parity);
void GetDerivative(optical *vi,optical *vf);
complejo interpolate(vector <complejo> &funcion,vector <double>  &r,double posicion,int puntos);
void  inelastic(parameters *parm);
void formfactor(phonon* peak,parameters *parm,nlpotential *vpn,nlpotential *vpp,cx_vec &f,lagrange* lag,lagrange* lag_theta);
void formfactor(optical *Up,cx_vec &f,double beta,parameters* parm);
double Wigner9j(float j1,float j2,float j12,float j3,float j4,float j34,float j13,float j24,float j);
double wig6j(double a,double b,double c, double d, double e, double f);
double wig9j(double a,double b,double c, double d, double e, double f, double g, double h, double z);
void ProtonNucleonPotential(nlpotential *vpn,nlpotential *vpp,double v0,double sigma,lagrange* lag,parameters* parm);
void InelasticTmatrix(cx_vec &tmatrix,cx_vec &ff,vector <state> &chi_p,vector <state> &chi_pp,lagrange *lag,
    cx_vec &exp_delta_coulomb_p,cx_vec &exp_delta_coulomb_pp,double kp,double kpp);
void InitializeDistortedWaves(vector <state> &chi_p,vector <state> &chi_pp,double mu_p,double Ei,double Ef,
   nlpotential* Up,parameters* parm,lagrange* lag,cx_vec &ps,cx_vec &exp_delta_coulomb_p,cx_vec &exp_delta_coulomb_pp);
void CrossSection(cx_vec &tmatrix,double kp,double kpp,double mu);
double dBE1dE(phonon* peak,lagrange* lag);
void LorentzianAverage(vec energies,cx_vec function_in,cx_vec &function_out,double gamma,int lagpoints,double wfactor,int points);
double Rfunction(float mp,float lp,float mlambda,float l);
void InelasticTmatrixAngular(cx_mat &tmatrix,cx_vec &ff,vector <state> &chi_p,vector <state> &chi_pp,lagrange *lag,
    cx_vec &exp_delta_coulomb_p,cx_vec &exp_delta_coulomb_pp,double kp,double kpp);
void CrossSectionAngular(cx_mat &tmatrix,double kp,double kpp,double mup,parameters* parm,cx_vec &ps);
void Broadening(const vector<state>& f,const vector<state>& g, const state& u,int lk,lagrange* lag,lagrange* lag_theta,parameters *parm);


