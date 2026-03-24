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
phonon::phonon(string fp,double rmax,int points,parameters* parm,lagrange* lag)
{
  int count,tz,Nh,lh,Np,lp,n,m,i,idx_particle,idx_hole,
    nfunctions,nr,npoints,radpoints,ntrans,smalltrans,lfilter,jpint,jhint,index;
  bool flag,flaghole,flagparticle,flagradial,nogsc;
  string line;
  complejo phase;
  streampos pos;
  double eh,ep,Xph,Yph,Eph,r,wf,deltar,Xtot,Ytot,norm,j,jp,jh,threshold,en_threshold,r_cutoff,delta;
  double Xadd1,Xadd2;
  vector<double> energy_h;
  vector<double> energy_p;
  vector<int> Lh;
  vector<int> Lp;
  vector<int> Jh;
  vector<int> Jp;
  vector<int> Tz;
  vector<double> rad;
  vector<int> smallvec;
  vec Lnorm;
  state dumb(points);
  // estado* state=new estado[1];
  state* state1=new state(points,lag);
  ifstream fp_phonon;
  ofstream fp_st;
  ofstream fp_phwf2;
  ifstream fp_radial;
  ofstream fpen;
  ofstream fp_output;
  fp_output.open(parm->fl_output, std::ios_base::app);
  double* D0=new double[1];
  double* rms=new double[1];
  complejo* phonon_wf=new complejo[points];
  complejo* phonon_wf2=new complejo[points];
  char*  pch=new char[100];
  char* cstr=new char[100];
  int cc;
  Lnorm.zeros(20);
  cout<<endl<<endl<<"*********************** Generating collective phonon  **********************\n";
  fp_output<<endl<<endl<<"*********************** Generating collective phonon  **********************"<<endl;
  threshold=parm->ampli_threshold;
  en_threshold=parm->en_threshold;
  r_cutoff=parm->radial_cutoff;
  fp_output<<" Energy threshold: "<<en_threshold<<" MeV\n";
  fp_output<<" Radial cutoff: "<<r_cutoff<<" fm\n";
  fp_output<<" Amplitude threshold X+Y="<<threshold<<" fm\n";
  lfilter=-1;
  if (lfilter>=0) fp_output<<"Computing L="<<lfilter<<" transitions only\n";
  fp_phonon.open(fp,ios::in);
  fp_radial.open(parm->fl_spwf,ios::in);
  cout<<"loading radial wavefunctions from "<<parm->fl_spwf<<endl;
  fp_output<<"loading radial wavefunctions from "<<parm->fl_spwf<<endl;
  fp_st.open("single_p_states.dat",ios::out);
  fp_phwf2.open("phonon_wf2.dat",ios::out);
  fpen.open("sp_basis.dat",ios::out);
  cout<<"Number of allocated radial points "<<points<<endl;
  if (!(fp_radial.is_open())) {
    cout<<"Radial wavefunctions file could not be opened"<<endl;
    fp_output<<"Radial wavefunctions file could not be opened"<<endl;
    exit(0);
  }
  getline(fp_phonon,line);
  // sscanf(line.c_str(),"%lf %d",&energy,&L);
  sscanf(line.c_str(),"%d %lf",&L,&energy);
  L=1;
  cout<<"loading phonon from "<<fp<<endl;
  cout<<"E="<<energy<<" L="<<L<<endl;
  //exit(0);
  fp_output<<"loading phonon from "<<fp<<endl;
  fp_output<<"E="<<energy<<" L="<<L<<endl;
  state1->radius=rmax;
  count=0;
  nfunctions=0;
  npoints=-1;
  deltar=double(parm->radius)/double(parm->points);
  while(getline(fp_radial,line))
    {
      strcpy(cstr,line.c_str());
      pch = strtok (cstr," ");
      cc=0;
      while (pch != NULL)
        {
          pch = strtok (NULL, " ");
          cc++;
        }
      if (cc>3)
        {
          nr=0;
          if (nfunctions==1) npoints=count-1;
          nfunctions=nfunctions+1;
          st.push_back(*state1);
        }
      else
        {
          if (nfunctions==1) rad.push_back(r);
          nr++;
        }
      //flagradial=getline(fp_radial,line);
      sscanf(line.c_str(),"%lf %lf",&r,&wf);
      count++;
    }
  delta=rad[5]-rad[4];  
  cout<<"Number of lines in input: "<<count<<endl;
  fp_output<<"Number of lines in input: "<<count<<endl;
  vector<vector <double> > radial_wf(nfunctions+1,vector<double>(npoints+1,1));
  cout<<"Number of radial functions: "<<nfunctions<<"   radial points: "<<npoints<<"  Size of vector of states: "<<st.size()<<endl;
  fp_output<<"Number of radial functions: "<<nfunctions<<"   radial points: "<<npoints<<endl;
  fp_radial.clear();
  fp_radial.seekg(0);
  nfunctions=-1;
  nr=0;
  count=0;
  while(getline(fp_radial,line))
    {
      // misc1<<nfunctions+1<<"  "<<count<<" ****  "<<line<<endl;
      strcpy(cstr,line.c_str());
      pch = strtok (cstr," ");
      cc=0;
      while (pch != NULL)
        {
          pch = strtok (NULL, " ");
          cc++;
        }
      if (cc>3)
        {
          nr=0;
          nfunctions=nfunctions+1;
        }
      else
        {
          radial_wf[nfunctions][nr]=wf;
          //  misc1<<"wave: "<<nr<<"  "<<radial_wf[nfunctions][nr]<<endl<<endl;
          nr++;
        }
      //flagradial=getline(fp_radial,line);
      sscanf(line.c_str(),"%lf %lf",&r,&wf);
      count++;
    }
  for (n=0;n<=nfunctions;n++)   
    {      
      for (nr=0;nr<parm->points;nr++)
        {
          r=deltar*(nr+1);
          index=int(r/delta)-1;
          if (index>=parm->points) index=parm->points-1; 
          if (index<0) index=0;
          st[n].r[nr]=r;
          // st[n].wf[nr]=radial_wf[n][index]/r;
          // cout<<n<<"  "<<nr<<"  "<<index<<"  "<<st.size()<<endl;
          st[n].wf[nr]=radial_wf[n][index]/rad[index];
          st[n].spec=1.;
        }
      for (nr=0;nr<lag->N;nr++)
        {
          index=int(lag->xr[nr]/delta)-1;
          if (index>=parm->points) index=parm->points-1; 
          if (index<0) index=0;
          st[n].r_reduced[nr]=lag->xr[nr];
          st[n].wf_reduced[nr]=radial_wf[n][index]/rad[index];
        }
    }
  count=0;
  Xtot=0.;
  Ytot=0.;
  norm=0.;
  nogsc=0; // flag for ground states correlations
  phase=1.; // phase of the Y components;
  if (nogsc) {
    cout<<"Calculation performed without ground state correlations\n";
    fp_output<<"Calculation performed without ground state correlations\n";
  }
    smalltrans=0.;
  ntrans=0;
  fp_output<<"Transitions under the "<<en_threshold<<" MeV threshold and over the |X+Y|="<<threshold<<" threshold"<<endl;
  Xadd1=0.;
  Xadd2=0.;
  while(getline(fp_phonon,line))
    { 
      // Paco format  +++++++++++++++++++++++++++++
      sscanf(line.c_str(),"%d %d %d %d %lf %d %d %d %lf %lf %lf %lf"
            ,&tz,&Nh,&lh,&jhint,&eh,&Np,&lp,&jpint,&ep,&Xph,&Yph,&Eph);
      cout<<"  tz:"<<tz<<"    Nh:"<<Nh<<"  lh:"<<lh<<"  jh:"<<jhint<<"  eh:"
          <<eh<<"  Np:"<<Np<<"  lp:"<<lp<<"  jp:"<<
        jpint<<"  ep:"<<ep<<"  X:"<<Xph<<"  Y:"<<Yph<<"  E:"<<Eph<<endl;
      jh=double(jhint/2.);
      jp=double(jpint/2.);
      ntrans++;
      // End of Paco format +++++++++++++++++++++++++++++      
      // tz=-1.;
      if((eh>en_threshold || ep>en_threshold) || abs(Xph+Yph)<threshold)
        {
          smalltrans++;
          Xph=0.;
          Yph=0.;
        }
      else
        {
          if((lfilter>=0) && (lfilter!=lh))
            {
              smalltrans++;
              Xph=0.;
              Yph=0.;
            }
          else
            {
              if(nogsc) 
              smallvec.push_back(count);
              fp_output<<" Transition number "<<ntrans<<"  lh: "<<lh<<"   jh: "<<jh<<
                "   Nh: "<<Nh<<"   Eh: "<<eh<<"  lp: "<<lp<<"   jp: "<<jp<<
                "   Nh: "<<Np<<"   Ep: "<<ep<<"   X: "<<Xph<<"   Y: "<<Yph<<"   Xadd1: "<<Xadd1<<"   Xadd2: "<<Xadd2<<endl;
            }
        }
      X.push_back(Xph);
      Y.push_back(real(phase)*Yph);
      Xso1.push_back(Xadd1);
      Xso2.push_back(Xadd2);
      if(eh>ep)
        {
          swap(ep,eh);
          swap(Nh,Np);
          swap(lh,lp);
          swap(jh,jp);
        }
      energy_h.push_back(eh);
      energy_p.push_back(ep);
      hole.push_back(Nh);
      particle.push_back(Np);
      //cout<<ntrans<<"  "<<hole[ntrans-1]<<"  "<<Nh<<"  "<<particle[ntrans-1]<<"  "<<Np<<endl;
      Lh.push_back(lh);
      Lp.push_back(lp);
      Jh.push_back(jh);
      Jp.push_back(jp);
      if(tz<0.) Tz.push_back(0.);
      if(tz>0.) Tz.push_back(1.);
      Xtot+=Xph*Xph;
      Ytot+=Yph*Yph;
      norm+=Xph*Xph-Yph*Yph;
      st[Nh-1].id=Nh;
      st[Nh-1].energy=eh;
      st[Nh-1].l=lh;
      st[Nh-1].j=jh;
      st[Nh-1].isospin=tz;
      st[Np-1].id=Np;
      st[Np-1].energy=ep;
      st[Np-1].l=lp;
      st[Np-1].j=jp;
      st[Np-1].isospin=tz;
      Lnorm(lh)+=Xph*Xph-Yph*Yph;
      count++;
      //cout<<"transitions: "<<count<<endl;
    }
  n_transitions=count;
  cout<<"Ground state correlations (0=yes,1=no): "<<nogsc<<endl;
  cout<<"Number of transitions: "<<n_transitions<<"   Norm of phonon: "<<norm<<"   Xsum: "<<Xtot<<"   Ysum: "<<Ytot<<"\n";
  cout<<"Number of transitions below the "<<en_threshold<<
    "  MeV threshold and over the |X+Y|="<<threshold<<" threshold: "<<n_transitions-smalltrans<<endl;

  fp_output<<"Ground state correlations (0=yes,1=no): "<<nogsc<<endl;
  fp_output<<"Number of transitions: "<<n_transitions<<"   Norm of phonon: "<<norm<<"   Xsum: "<<Xtot<<"   Ysum: "<<Ytot<<"\n";
  fp_output<<"Number of transitions below the "<<en_threshold<<
    "  MeV threshold and over the |X+Y|="<<threshold<<" threshold: "<<n_transitions-smalltrans<<endl;
  fp_output<<"Angular momentum content: \n";
  for(n=0;n<20;n++)
    {
      fp_output<<"L="<<n<<"  content: "<<Lnorm(n)<<"  amplitude: "<<sqrt(Lnorm(n))<<"\n";
    }
  for(n=0;n<n_transitions;n++)
    {
      //cout<<n<<endl;
      if(nogsc==1)
        {
          X[n]=X[n]/sqrt(Xtot);
          Y[n]=0.;
        }
        for(m=0;m<npoints;m++)
        {
          phonon_wf2[m]+=(X[n]+Y[n])*radial_wf[hole[n]-1][m]*radial_wf[particle[n]-1][m];
        }
    }
  for(m=0;m<npoints;m++)
    {

      fp_phwf2<<rad[m]<<"  "<<real(phonon_wf2[m])<<"  "<<imag(phonon_wf2[m])<<endl;
    }
  n_states=nfunctions;
  for(n=0;n<st[0].r.size();n++)
    {
      //cout<<"  point: "<<n<<endl;
      fp_st<<st[0].r[n];
      for(m=0;m<=n_states;m++)
        {
          fp_st<<"  "<<real(st[m].wf[n]);
          //fp_st<<"  "<<real(st[m].wf[n])*st[0].r[n];
          if (st[0].r[n]>r_cutoff) st[m].wf[n]=0.;
        }
      fp_st<<endl;
    }
  fpen<<" ************ Single particle basis for phonon calculation    *********************"<<"\n";
  fpen<<"Number of single-particle states: "<<n_states+1<<endl;
  fpen<<"Index   "<<"          L"<<"             J"<<"             Energy"<<"\n";
  for(m=0;m<=n_states;m++)
    {
		fpen<<"  "<<m+1<<"..........."<<" "<<st[m].l<<"..........."<<" "<<st[m].j<<"..........."<<st[m].energy<<endl;
    }
  fp_output.flush();
  // delete[] state;
  delete[] D0;
  delete[] rms;
  delete[]  phonon_wf;
  delete[] phonon_wf2;
  delete[]  pch;
  delete[] cstr;
}
/*****************************************************************************
Linear interpolation, vector version
*****************************************************************************/
complejo interpolate(vector <complejo> &funcion,vector <double>  &r,double posicion,int puntos)
{
  // return 0.;
  double delta_r;
  int idx;
  if (puntos<3) Error("El numero de puntos debe ser mayor que 3!");
  delta_r=r[puntos-1]-r[puntos-2];
  idx=int(ceil(posicion/delta_r));
  if(idx>puntos-2) return funcion[puntos-1];
  if(idx<1) return funcion[0];
  if (isnan(abs(funcion[idx]+(funcion[idx+1]-funcion[idx])*(posicion-r[idx])/delta_r)))
    {
      cout<<delta_r<<"  "<<r[puntos-1]<<"  "<<idx<<"  "<<funcion[idx]<<"  "<<funcion[idx+1]<<endl;
      Error("NaN in interpola_cmpx");
    }
  return (funcion[idx]+(funcion[idx+1]-funcion[idx])*(posicion-r[idx])/delta_r);
}

