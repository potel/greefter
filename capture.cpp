#include <fstream>
#include <iostream>
#include <armadillo>
#include <ctime>
#include <sstream>
using namespace arma;
#include <chrono>
using namespace std::chrono;
using namespace std;
#include "greefter.h"
#include "structs.h"
#include "declarations.h"
void capture(parameters *parm)
{
    ofstream fp_spectral("spectral_function.txt");
    ofstream fp_S("Smatrix.txt");
    ofstream fp_delta("phase_shifts.txt");
    ofstream fp_cross("cross_sections.txt");
    ofstream fp_cross_dc("cross_direct_compound.txt");
    ofstream fp_volint("volume_int.txt");
    ofstream fp_v0("potential0.txt");
    ofstream fp_v1("potential1.txt");
    int n,l;
    int numstates=parm->num_levels;
    int energies=ceil((parm->emax-parm->emin)/parm->estep);
    bool istrue;
    double k,mass,A_target,A_projectile,gamma,wfactor;
    complejo jost;
    cout<<"Number of energies: "<<energies<<endl;
    cx_vec ps(energies+2),c,S(energies+2),S_av(energies+2),ps_av(energies+2);
    vec en(energies+2);
    vec elastic(energies+2);
    vec reaction(energies+2);
    vec reaction_compound(energies+2);
    vec reaction_direct(energies+2);
    vec elastic_compound(energies+2);
    vec elastic_direct(energies+2);
    cx_vec Jv(energies+2);
    lagrange lag(parm->points,parm->lagpoints,parm->lag_box);
    lag.LagrangeBasis();
    vector <state> overlaps(numstates+1,state(parm->points,&lag));
    state *chi=new state(parm->points,&lag);
    optical *v0=new optical(parm->points,parm->radius,parm->lagpoints);  
    optical *v1=new optical(parm->points,parm->radius,parm->lagpoints);
    optical *vpol=new optical(parm->points,parm->radius,parm->lagpoints);
    optical *vtotal=new optical(parm->points,parm->radius,parm->lagpoints);       
    cx_mat gf = zeros<cx_mat>(parm->lagpoints, parm->lagpoints);
    A_target=parm->Z_target+parm->N_target;
    A_projectile=parm->Z_b+parm->Z_x+parm->N_b+parm->N_x;
    for (n=0;n<2;n++)
    {
      parm->potentials[n].Aprojectile=A_projectile;
      parm->potentials[n].Atarget=A_target;
      parm->potentials[n].Fill(&lag);
      parm->potentials[n].Fill(parm->points,parm->radius);
    }
    // static potential
    v0=&parm->potentials[0];
    v0->type="locnloc";
    v0->nlpot=zeros<cx_mat>(parm->points,parm->points);
    v0->nlpot_reduced=zeros<cx_mat>(lag.N,lag.N);

    //  coupling potential
    v1=&parm->potentials[1];
    v1->type="locnloc";
    v1->nlpot=zeros<cx_mat>(parm->points,parm->points);
    v1->nlpot_reduced=zeros<cx_mat>(lag.N,lag.N);

    //  polarization potential
    vpol->type="locnloc";
    vpol->pot_reduced=zeros<cx_mat>(parm->points);
    vpol->nlpot=zeros<cx_mat>(parm->points,parm->points);
    vpol->nlpot_reduced=zeros<cx_mat>(lag.N,lag.N);
    vpol->r=v0->r;
    vpol->r_reduced=v0->r_reduced;

    //  total potential
    vtotal->type="locnloc";
    vtotal->pot_reduced=v0->pot_reduced;
    vtotal->nlpot=zeros<cx_mat>(parm->points,parm->points);
    vtotal->nlpot_reduced=zeros<cx_mat>(lag.N,lag.N);
    vtotal->r=v0->r;
    vtotal->r_reduced=v0->r_reduced;
    GetDerivative(v1,v1);
    Write(v0->r_reduced,v0->pot_reduced,&fp_v0); 
    Write(v1->r_reduced,v1->pot_reduced,&fp_v1); 
    n=ReadPoles(overlaps,parm->state_file,parm->fl_output);
    if(n!=parm->num_levels)
    {
      cout<<"Number of levels mismatch "<<endl;
      exit(0);
    }
    cout<<"Number of poles: "<<n<<"\n";
    mass=1.;
    n=0;
    l=0;
    en(0)=parm->emin;
    do 
    {
      // cout<<"Energy: "<<en(n)<<endl;
        // v0->nlpot_reduced.zeros();
        k=sqrt(2.*mass*AMU*abs(en(n)))/HC;
        cout<<"Energy: "<<en(n)<<"    k: "<<k<<endl;
        if (!parm->only_direct) PolarizationPotential(1.,0,0,en(n),v0,vpol,v1,parm,&lag,overlaps);
        vtotal->nlpot_reduced=vpol->nlpot_reduced; 
        SuperGreen(mass,0.,vtotal,&lag,l,en(n),gf,parm->width,5.);
        Jv(n)=VolIntegral(vtotal,&lag);
        fp_volint<<en(n)<<"  "<<real(Jv(n))<<"  "<<imag(Jv(n))<<endl;
        fp_spectral<<en(n)<<"  "<<abs(trace(imag(gf)))<<endl;
        chi->l=l;
        chi->energy=en(n);
        if(en(n)>0) ps(n)=chi->GenScatt(mass,0.,vtotal,&lag,c);
        if(en(n)<0) jost=chi->GenBound(mass,0.,vtotal,&lag,c);
        // exit(0);
        // Write(chi->r_reduced,chi->wf_reduced,&misc3);
        // Write(v0->r_reduced,v0->pot_reduced,&misc2); 
        // WriteDiagonal(v0->r_reduced,v0->nlpot_reduced,&misc3);
        // exit(0);
        // misc3<<en(n)<<"  "<<real(ps(n))<<"  "<<imag(ps(n))<<"  "<<abs(ps(n))<<endl;
        S(n)=exp(2.*I*ps(n));
        elastic(n)=(4.*PI/(k*k))*(2*l+1)*abs(sin(ps(n))*sin(ps(n)))*10.;
        reaction(n)=(PI/(k*k))*(2*l+1)*(1.-abs(S(n))*abs(S(n)))*10.;
        if(real(ps(n))<0.) ps(n)=ps(n)+PI;
        if(real(ps(n))>PI) ps(n)=ps(n)-PI;
        fp_S<<en(n)<<"  "<<real(S(n))<<"  "<<imag(S(n))<<"  "<<abs(S(n))<<endl;
        fp_delta<<en(n)<<"  "<<real(ps(n))<<"  "<<imag(ps(n))<<"  "<<abs(ps(n))<<endl;
        fp_cross<<en(n)<<"  "<<elastic(n)<<"  "<<reaction(n)<<endl;
        fp_volint<<en(n)<<"  "<<real(Jv(n))<<"  "<<imag(Jv(n))<<endl;
        n++;
        en(n)=en(n-1)+parm->estep;
    }
    while((en(n)<parm->emax));
    gamma=0.01;
    wfactor=5.;
    cout<<"Lorentzian averaging with gamma="<<gamma<<", averaging interval="<<wfactor<<endl;
    LorentzianAverage(en,S,S_av,gamma,50,wfactor,parm->points);
    LorentzianAverage(en,ps,ps_av,gamma,50,wfactor,parm->points);
    n=0.;
    do
    {
      k=sqrt(2.*mass*AMU*abs(en(n)))/HC;
      elastic_direct(n)=(4.*PI/(k*k))*(2*l+1)*abs(sin(ps_av(n))*sin(ps_av(n)))*10.;
      reaction_direct(n)=(PI/(k*k))*(2*l+1)*(1.-abs(S_av(n))*abs(S_av(n)))*10.;
      elastic_compound(n)=(4.*PI/(k*k))*(2*l+1)*abs(sin(ps(n)-ps_av(n))*sin(ps(n)-ps_av(n)))*10.;
      reaction_compound(n)=(PI/(k*k))*(2*l+1)*(1.-abs(S(n)-S_av(n))*abs(S(n)-S_av(n)))*10.;
      misc3<<en(n)<<"  "<<real(S(n))<<"  "<<imag(S(n))<<"  "<<abs(S(n))<<"  "<<real(S_av(n))<<"  "<<imag(S_av(n))<<"  "<<abs(S_av(n))<<endl;
      fp_cross_dc<<en(n)<<"  "<<elastic_direct(n)<<"  "<<elastic_compound(n)<<"  "<<reaction_direct(n)<<"  "<<reaction_compound(n)<<endl;
      // misc2<<en(n)<<"  "<<real(ps(n))<<"  "<<imag(ps(n))<<"  "<<abs(ps(n))<<endl;
      n++;
    }
    while(n<en.size());
}

void PolarizationPotential(double mass,double q1q2,int l, double energy, nlpotential *Vstatic, nlpotential *V, 
      nlpotential *coupling,parameters *parm, lagrange *lag, vector <state>& overlaps)
{
  int i,j,k;
  double Sk,en,boost;
  complejo spur;
  cx_vec volint=zeros<cx_vec>(overlaps.size());
  cx_vec volint_partial=zeros<cx_vec>(overlaps.size());
  cx_mat gf = zeros<cx_mat>(parm->lagpoints, parm->lagpoints);
  V->nlpot_reduced.zeros();
  boost=1.;
  for(k=0;k<overlaps.size();k++)
  {
    Sk=overlaps[k].spec*boost;
    en=energy+parm->threshold-overlaps[k].energy;
    // en=energy-overlaps[k].energy;
    if(overlaps[k].l==l) SuperGreen(mass,q1q2,Vstatic,lag,l,en,gf,parm->width,5.);
    spur=trace(gf);
    volint_partial(k)=0.;
    for(i=0;i<lag->N;i++)
    {
      for(j=i;j<lag->N;j++)
      {
        V->nlpot_reduced(i,j)+=coupling->pot_reduced(i)*gf(i,j)*coupling->pot_reduced(j)*Sk*Sk*
        (2./(lag->a*(lag->w[i]*lag->w[j])));
        V->nlpot_reduced(j,i)=V->nlpot_reduced(i,j);
        volint_partial(k)+=gf(i,j)*Sk*Sk
          *V->r_reduced[i]*V->r_reduced[j]*lag->a*lag->a*lag->w[i]*lag->w[j]/4.;
      }
    }
    volint(k)=VolIntegral(V,lag);
  }
}


/**
   Reads the poles from the parameter file
*/
int ReadPoles(vector <state>& overlaps,string file_in,string file_out)
{
  ifstream fl_in;
  ofstream fl_out;
  string str,word;
  istringstream stream;
  int count,parity,n;
  float spin;
  double en,gamma,cs;
  fl_in.open(file_in);
  fl_out.open(file_out);
  if (!fl_in.is_open()) {cout<<"Couldn't open file "<<file_in<<"\n"; exit(0);}
  count=0;
  fl_out<<"######### excited states  ##########\n";
  while(getline(fl_in,str))
    {
    //   cout<<count<<endl;
      fl_out<<str<<"\n";
      stream.str(str);
      stream>>word;
      en=stod(word);
      stream>>word;
      gamma=stod(word);
      stream>>word;
      spin=stod(word);
      stream>>word;
      parity=stoi(word);
      stream>>word;
      cs=stod(word);
      overlaps[count].l=spin;
      overlaps[count].j=spin+0.5;
      overlaps[count].energy=en;
      overlaps[count].spec=cs;
      stream.clear();
      stream.seekg(0);
      count++;
    }
  return count;
}

