#include <fstream>
#include <iostream>
#include <armadillo>
#include <ctime>
#include <sstream>
#include <gsl/gsl_sf_coulomb.h> // Include GSL header for Coulomb functions
using namespace arma;  
#include <chrono> 
using namespace std::chrono;
using namespace std; 
#include "greefter.h"
#include "structs.h"
#include "declarations.h"
#define SIGN(a) (((a) < 0) ? (-1) : (1))
const double precision = 1E-10,sqrt_precision = 1E-5;
#include "complex_functions.H"
// #include "cwfcomp.H"
#include "cwfcomp.cpp"
#include "test_rec_rel.cpp"
ofstream fp_pot0("potential0.txt");
ofstream fp_pot1("potential1.txt"); 
ofstream fp_pot2("potential2.txt"); 
ofstream fp_pot3("potential3.txt");
ofstream fp_pot4("potential4.txt");
ofstream misc1("misc1.txt");
ofstream misc2("misc2.txt");
ofstream misc3("misc3.txt");
ofstream misc4("misc4.txt");
ofstream misc5("misc5.txt");
ofstream misc6("misc6.txt");
ofstream misc7("misc7.txt");
ofstream misc8("misc8.txt");
ofstream misc9("misc9.txt");
ofstream misc10("misc10.txt");
ofstream output("output.txt");
ofstream phase("phase-shifts.txt");
ofstream abs_cx("absorption.txt");
ofstream fp_cr("reaction-cx.txt");
ofstream fp_total("total-cx.txt");
ofstream fp_potential("potential.txt");
ofstream fp_l_density("level_density.txt");
ofstream fp_t_coefficients("t-coefficients.txt");
ofstream fp_smatrix("smatrix.txt");
/// @file

void Error(const string message)
{
  cout<<message<<"\n";
  output<<message<<"\n";
}

/**
   Generate scattering wavefunction computed with the Lagrange mesh method,
   and returns the phase shift. The resulting wavefunction is defined only in
   the mesh points. Valid for local and non local potentials.
   Potentials have to be defined at the mesh points, defined in lag.
   c returns the coefficients of the Lagrange expansion of the wavefunction. The returned
   wavefunction has no units.
*/
complejo state::GenScatt(double mass,double q1q2, nlpotential *potential, lagrange *lag,cx_vec &c)
{
  double hbarx,central,part3,part4,ri,rj,q,etac,
    exp_F,exp_G,delta_a;
  complejo pot,Rmatrix,Hp,Hm,Hmp,Hpp,S,phase_shift,factor,vloc, c_norm;
  int i,j;
  gsl_sf_result F,G,Fp,Gp;
  if(energy==0.) energy=1.e-8;
  hbarx=HC*HC/(2.*AMU*mass);
  q=sqrt(energy/hbarx);
  k=q;
  etac=q1q2*mass*E2HC*AMU/(HC*q);
  cx_mat TLmatrix=zeros<cx_mat>(lag->N,lag->N);
  cx_mat Vmatrix=zeros<cx_mat>(lag->N,lag->N);
  cx_mat Gmatrix=zeros<cx_mat>(lag->N,lag->N);
  vec basis_a(lag->N);
  int numpoles,n;
  if(potential->type=="nloc" || potential->type=="locnloc") numpoles=potential->poles.n_elem;
  basis_a=lag->basis.row(lag->basis.n_rows-1).t(); // vector of length N with the value of each Lagrange function at a
  int status = gsl_sf_coulomb_wave_FG_e(etac,q*lag->a,l,0,&F,&Fp,&G,&Gp,&exp_F,&exp_G);
  if (status != GSL_SUCCESS) {
    Error("Error computing Coulomb wave functions");
    return complejo(0, 0); // or handle the error appropriately
  }
  // Compute Coulomb wave functions F and G and their derivatives Fp and Gp at q*lag->a
  // etac: Sommerfeld parameter
  // q*lag->a: argument of the Coulomb functions
  // l: angular momentum quantum number
  // 0: Coulomb function flag (0 for regular and irregular Coulomb functions)
  // &F, &Fp: pointers to store the regular Coulomb function and its derivative
  // &G, &Gp: pointers to store the irregular Coulomb function and its derivative
  // &exp_F, &exp_G: pointers to store the exponential factors
  gsl_sf_coulomb_wave_FG_e(etac, q * lag->a, l, 0, &F, &Fp, &G, &Gp, &exp_F, &exp_G);
  Hp=(G.val+I*F.val);
  Hm=(G.val-I*F.val);
  Hpp=q*(Gp.val+I*Fp.val);
  Hmp=q*(Gp.val-I*Fp.val);
  // Kinetic energy, Bloch term and energy eigenvalue
  for(i=0;i<lag->N;i++)
    {
      TLmatrix(i,i)=hbarx*((4.*lag->N*lag->N+4.*lag->N+3.0)*lag->x[i]*(1.-lag->x[i])-6.*lag->x[i]+1.)/
        (3.*lag->a*lag->a*(lag->x[i]*lag->x[i])*((1.-lag->x[i])*(1.-lag->x[i])))-energy;
      for(j=i+1;j<lag->N;j++)
        {
          part3=pow(-1.,i+j)/(lag->a*lag->a*sqrt(lag->x[i]*lag->x[j]*(1.-lag->x[i])*(1.-lag->x[j])));
          part4=(lag->N*lag->N*1.+lag->N*1.0+1.0+(lag->x[i]+lag->x[j]-2.*lag->x[i]*lag->x[j])/
                 ((lag->x[i]-lag->x[j])*(lag->x[i]-lag->x[j]))-1./(1.-lag->x[i])-1./(1.-lag->x[j]));
          TLmatrix(i,j)=hbarx*part3*part4;
          TLmatrix(j,i)=TLmatrix(i,j);
        }
    }
  //cout <<" potential->nlpot_reduced" << potential->nlpot_reduced << endl ; //G.S.
  // Potential (multiplied by rj*rj), including central potential and energy
  for(i=0;i<lag->N;i++)
    {
      ri=lag->a*lag->x[i];
      Vmatrix(i,i)=potential->pot_reduced(i)+hbarx*l*(l+1.)/(ri*ri);  // central potential and energy
      if(potential->type=="nloc" || potential->type=="locnloc")
        {
          for(j=0;j<lag->N;j++)
            {
              rj=lag->a*lag->x[j];
              Vmatrix(i,j)+=lag->a*sqrt(lag->w[i]*lag->w[j]/4.)*potential->nlpot_reduced(i,j);
            }
        }
    }
  Gmatrix=inv(TLmatrix+Vmatrix);
  Rmatrix=hbarx*dot(basis_a.t(),Gmatrix*basis_a)/lag->a;
  S=(Hm-lag->a*Rmatrix*Hmp)/(Hp-lag->a*Rmatrix*Hpp); 
  phase_shift=-I*log(S)/2.;
  c_norm=I;
  c=c_norm*hbarx*(Hmp-S*Hpp)*Gmatrix*basis_a/2.;  // c coefficients (see eq. (3.13))
  for(i=0;i<lag->N;i++)
    {
      r_reduced(i)=lag->a*lag->x[i];
      wf_reduced(i)=c(i)/sqrt(lag->a*lag->w[i]/2.);
    }
  return phase_shift;
}

/**
   Generate bound wavefunction computed with the Lagrange mesh method.
   The resulting wavefunction is defined only in
   the mesh points. Valid for local and non local potentials.
   Potentials have to be defined at the mesh points, defined in lag.
   c returns the coefficients of the Lagrange expansion of the wavefunction.
*/
complejo state::GenBound(double mass,double q1q2, nlpotential *potential, lagrange *lag,cx_vec &c)
{
  double hbarx,central,part3,part4,ri,rj,q,etac,
    exp_F,exp_G,delta_a,width,sum;
  complejo pot,Rmatrix,W,Wi,Wp,Wip,S,phase_shift,factor,vloc
    ,jost,wf,norm;
  int i,j;
  gsl_sf_result F,G,Fp,Gp;
  if(energy==0.) energy=-0.000001;
  hbarx=HC*HC/(2.*AMU*mass);
  q=sqrt(abs(energy)/hbarx);
  k=q;
  etac=q1q2*mass*E2HC*AMU/(HC*q);
  width=0.05;
  cx_mat TLmatrix=zeros<cx_mat>(lag->N,lag->N);
  cx_mat Vmatrix=zeros<cx_mat>(lag->N,lag->N);
  cx_mat Gmatrix=zeros<cx_mat>(lag->N,lag->N);
  cx_mat Ematrix=eye<cx_mat>(lag->N,lag->N)*(energy+I*width);
  cx_mat eigvecs;
  cx_vec eigvals;
  cx_mat eigvecsi;
  cx_vec eigvalsi;
  vec reigvals;
  vec reigvalsi;

  cx_mat V2=zeros<cx_mat>(lag->N,lag->N);
  cx_mat G2=zeros<cx_mat>(lag->N,lag->N); 
  vec basis_a(lag->N);
  int numpoles,n;
  if(potential->type=="nloc" || potential->type=="locnloc") numpoles=potential->poles.n_elem;
  basis_a=lag->basis.row(lag->basis.n_rows-1).t(); // vector of length N with the value of each Lagrange function at a
  // Initialization of Wittaker  functions at a
  // W=pow(2.*q*lag->a,-etac)*exp(-q*lag->a);
  // Wi=pow(2.*q*lag->a,-etac)*exp(q*lag->a);
  // Wp=-q*pow(2.*q*lag->a,-etac)*exp(-q*lag->a);
  // Wp=-q*exp(-q*lag->a);
  W=exp(-q*lag->a);
  Wi=exp(q*lag->a);
  Wp=-q*W;
  Wip=q*Wi;



  // Kinetic energy, Bloch term and energy eigenvalue
  for(i=0;i<lag->N;i++)
    {
      TLmatrix(i,i)=hbarx*((4.*lag->N*lag->N+4.*lag->N+3.0)*lag->x[i]*(1.-lag->x[i])-6.*lag->x[i]+1.)/
        (3.*lag->a*lag->a*(lag->x[i]*lag->x[i])*((1.-lag->x[i])*(1.-lag->x[i])));
      for(j=i+1;j<lag->N;j++)
        {
          part3=pow(-1.,i+j)/(lag->a*lag->a*sqrt(lag->x[i]*lag->x[j]*(1.-lag->x[i])*(1.-lag->x[j])));
          part4=(lag->N*lag->N*1.+lag->N*1.0+1.0+(lag->x[i]+lag->x[j]-2.*lag->x[i]*lag->x[j])/
                 ((lag->x[i]-lag->x[j])*(lag->x[i]-lag->x[j]))-1./(1.-lag->x[i])-1./(1.-lag->x[j]));
          TLmatrix(i,j)=hbarx*part3*part4;
          TLmatrix(j,i)=TLmatrix(i,j);
        }
    }
  // Potential (multiplied by rj*rj), including central potential and energy
  for(i=0;i<lag->N;i++)
    {
      ri=lag->a*lag->x[i];
      Vmatrix(i,i)=potential->pot_reduced(i)+hbarx*l*(l+1.)/(ri*ri);  // central potential and energy
      if(potential->type=="nloc" || potential->type=="locnloc")
        {
          for(j=0;j<lag->N;j++)
            {
              rj=lag->a*lag->x[j];
              Vmatrix(i,j)+=lag->a*sqrt(lag->w[i]*lag->w[j]/4.)*potential->nlpot_reduced(i,j);
            }
        }
    }
    // WriteDiagonal(potential->r_reduced,potential->nlpot_reduced,&misc3);
  eig_gen(eigvals,eigvecs,TLmatrix+Vmatrix);
  // reigvals=sort(real(eigvals));
  Gmatrix=inv(TLmatrix+Vmatrix-Ematrix);
  // eig_gen(eigvalsi,eigvecsi,Gmatrix);
  // reigvalsi=sort(real(eigvalsi),"descend");
  // sum=0.;
  // for(i=0;i<lag->N;i++)
  // {
  //   // misc2<<i<<" "<<reigvals(i)<<" "<<reigvalsi(i)<<" "<<1./(reigvals(i)-energy)<<endl;
  //   // misc2<<i<<" "<<eigvals(i)<<" "<<eigvalsi(i)<<" "<<1./(eigvals(i)-energy-I*width)<<endl;
  //   sum+=real(width/((energy-eigvals(i))*(energy-eigvals(i))+width*width));
  // }
  // misc3<<energy<<"  "<<trace(imag(Gmatrix))<<"  "<<sum<<endl;
  // misc2<<sort(real(eigvals))<<"\n";
  // misc2<<"**************"<<"\n"<<"\n";
  // exit(0);
  // misc2<<endl<<" +++++++++ Inverse ++++++++++++ energy: "<<energy<<endl<<endl;
  // misc2<<sort(real(eigvalsi),"descend")<<"\n";
  // misc2<<"**************"<<"\n"<<"\n";
  // exit(0);
  // misc2<<real(eigvals)<<"\n";
  Rmatrix=hbarx*dot(basis_a.t(),Gmatrix*basis_a)/lag->a;
  S=(W-lag->a*Rmatrix*Wp)/(Wi-lag->a*Rmatrix*Wip);
  jost=Wi-lag->a*Rmatrix*Wip;
  // misc5<<energy<<"  "<<real(jost)<<"  "<<imag(jost)<<abs(jost)<<endl;
  phase_shift=-I*log(S)/2.;
  c=I*hbarx*(Wp-S*Wip)*Gmatrix*basis_a/2.;  // c coefficients (see eq. (3.13))
  for(i=0;i<lag->N;i++)
    {
      r_reduced(i)=lag->a*lag->x[i];
      wf_reduced(i)=c(i)/sqrt(lag->a*lag->w[i]/2.);
    }
  return jost;
}

/**
   Generate bound wavefunction computed with the Lagrange mesh method,
   rescaling the potential with a constant to obtain the desired energy and
   number of nodes. The resulting wavefunction is defined only in
   the mesh points. Valid for local and non local potentials.
   Potentials have to be defined at the mesh points, defined in lag.
   c-> returns the coefficients of the Lagrange expansion of the wavefunction.
   Returns the potential scaling factor. If it returns 0, the subroutine has failed. 
   The variable scale is the initial scaling factor. The variable tolerance is the 
   maximum value of the difference between the energy and the computed eigenvalue.
*/
short int state::GenBound(double mass,double q1q2, nlpotential *potential, lagrange *lag,
                          double scale,double tolerance)
{
  double hbarx,central,part3,part4,ri,rj,q,etac,
    exp_F,exp_G,delta_a;
  complejo pot,Rmatrix,W,Wi,Wp,Wip,S,phase_shift,factor,vloc
    ,jost;
  int i,j;
  short int flag;
  gsl_sf_result F,G,Fp,Gp;
  if(energy==0.) energy=-0.000001;
  hbarx=HC*HC/(2.*AMU*mass);
  q=sqrt(abs(energy)/hbarx);
  k=q;
  etac=q1q2*mass*E2HC*AMU/(HC*q);
  cx_mat TLmatrix=zeros<cx_mat>(lag->N,lag->N);
  cx_mat Vmatrix=zeros<cx_mat>(lag->N,lag->N);
  cx_mat Gmatrix=zeros<cx_mat>(lag->N,lag->N);
  cx_mat Ematrix=eye<cx_mat>(lag->N,lag->N)*energy;
  cx_mat eigvecs;
  cx_vec eigvals;
  mat eigen;
  vec basis_a(lag->N);
  int numpoles,n;
  if(potential->type=="nloc" || potential->type=="locnloc") numpoles=potential->poles.n_elem;
  basis_a=lag->basis.row(lag->basis.n_rows-1).t(); // vector of length N with the value of each Lagrange function at a
  // Initialization of Wittaker  functions at a
  W=exp(-q*lag->a);
  Wi=exp(q*lag->a);
  Wp=-q*W;
  Wip=q*Wi;



  // Kinetic energy, Bloch term and energy eigenvalue
  for(i=0;i<lag->N;i++)
    {
      TLmatrix(i,i)=hbarx*((4.*lag->N*lag->N+4.*lag->N+3.0)*lag->x[i]*(1.-lag->x[i])-6.*lag->x[i]+1.)/
        (3.*lag->a*lag->a*(lag->x[i]*lag->x[i])*((1.-lag->x[i])*(1.-lag->x[i])));
      for(j=i+1;j<lag->N;j++)
        {
          part3=pow(-1.,i+j)/(lag->a*lag->a*sqrt(lag->x[i]*lag->x[j]*(1.-lag->x[i])*(1.-lag->x[j])));
          part4=(lag->N*lag->N*1.+lag->N*1.0+1.0+(lag->x[i]+lag->x[j]-2.*lag->x[i]*lag->x[j])/
                 ((lag->x[i]-lag->x[j])*(lag->x[i]-lag->x[j]))-1./(1.-lag->x[i])-1./(1.-lag->x[j]));
          TLmatrix(i,j)=hbarx*part3*part4;
          TLmatrix(j,i)=TLmatrix(i,j);
        }
    }
  // Potential (multiplied by rj*rj), including central potential and energy
  for(i=0;i<lag->N;i++)
    {
      ri=lag->a*lag->x[i];
      Vmatrix(i,i)=scale*potential->pot_reduced(i)+hbarx*l*(l+1.)/(ri*ri)+
        lag->a*sqrt(lag->w[i]*lag->w[i]/4.)*potential->nlpot_reduced(i,i);  // central potential and energy
      if(potential->type=="nloc" || potential->type=="locnloc")
        {
          for(j=i+1;j<lag->N;j++)
            {
              rj=lag->a*lag->x[j];
              Vmatrix(i,j)=lag->a*sqrt(lag->w[i]*lag->w[j]/4.)*potential->nlpot_reduced(i,j);
              Vmatrix(j,i)=Vmatrix(i,j);
            }
        }
    }
  eig_gen(eigvals,eigvecs,TLmatrix+Vmatrix);
  eigen=sort(real(eigvals));
  if( (abs(eigen(nodes)-energy)<tolerance) && eigen(nodes)<0. )
    {
      Gmatrix=inv(TLmatrix+Vmatrix-Ematrix);
      Rmatrix=hbarx*dot(basis_a.t(),Gmatrix*basis_a)/lag->a;
      S=(W-lag->a*Rmatrix*Wp)/(Wi-lag->a*Rmatrix*Wip);
      jost=Wi-lag->a*Rmatrix*Wip;
      phase_shift=-I*log(S)/2.;
      c=I*hbarx*(Wp-S*Wip)*Gmatrix*basis_a/2.;  // c coefficients (see eq. (3.13))
      //misc2<<"********************************"<<"\n";
      //misc2<<eigen<<"\n";
      c=normalise(c);
      for(i=0;i<lag->N;i++)
        {
          r_reduced(i)=lag->a*lag->x[i];
          wf_reduced(i)=c(i)/sqrt(lag->a*lag->w[i]/2.);
        }
      return 0;
    }
  else if( (eigen(nodes)-energy)<0. )
    {
      return -1;
    }
  else
    {
      return 1;
    }
}







/**
   Generate positive energy regular and irregular solutions
   computed with the Lagrange mesh method,
   and returns the regular phase shift. Valid for local and non local potentials.
   Potentials have to be defined at the mesh points, defined in the lag object.
   The regular solution is returned in state st. The irregular solution is returned in state st_i.
   The regular Lagrange basis is defined from 0 to lag->a.
   The irregular Lagrange basis is defined from lag->a1 to lag->a2.
   Note that the reduced wafefunctions are defined in the regular Lagrange points,
   both for the regular and the irregular solutions.
   The equation numbers labeled DB correspond to
   P. Descouvemont and D. Baye, Rep. Prog. Phys. 73 (2010) 036301,
   equations labeled GP correspond to my notes
*/

complejo GreenFunction(double mass,double q1q2, nlpotential *potential,lagrange *lag,
                       lagrange *lag_i,cx_vec &c,cx_vec &c_i,state *st,state *st_i,double width)
{
  double hbarx,central,part1,part2,part3,part4,ri,rj,q,etac,
    exp_F,exp_G,delta_a,bloch,bloch2,nr,ni,energy,delta;
  complejo pot,Rmatrix,Hp,Hm,Hmp,Hpp,Hp_i,Hm_i,Hmp_i,Hpp_i,
    S,S_i,phase_shift,phase_shift_i,factor,vloc
    ,R0a,Raa,utildep_a,utilde_a,up_a,u_a,sum,sum1,sum2,sum3,potint, c_norm, c_norm_i;
  int i,j,l;
  gsl_sf_result F,G,Fp,Gp;
  energy=st->energy;
  if(energy != st_i->energy) {cout<<"ERROR: energy mismatch in GreenFunction"; exit(0);}
  l=st->l;
  if(l != st_i->l) {cout<<"ERROR: angular momentum mismatch in GreenFunction"; exit(0);}
  if(energy==0.) energy=0.000001;
  if(energy<0.) {cout<<"ERROR: energy="<<energy<<"<0 in function GreenFunction"<<endl; exit(0);}
  hbarx=HC*HC/(2.*AMU*mass);
  q=sqrt(energy/hbarx); // momentum
  etac=q1q2*mass*E2HC*AMU/(HC*q); // Sommerfeld parameter
  cx_mat TLmatrix=zeros<cx_mat>(lag->N,lag->N); //Kinetic energy matrix (regular)
  cx_mat Vmatrix=zeros<cx_mat>(lag->N,lag->N); //Potential  matrix (regular)
  cx_mat Gmatrix=zeros<cx_mat>(lag->N,lag->N); //Green's funcion (regular)
  cx_mat TLmatrix_i=zeros<cx_mat>(lag_i->N,lag_i->N); //Kinetic energy matrix (irregular)
  cx_mat Vmatrix_i=zeros<cx_mat>(lag_i->N,lag_i->N); //Potential  matrix (irregular)
  cx_mat Gmatrix_i=zeros<cx_mat>(lag_i->N,lag_i->N); //Green's funcion (irregular)
  cx_mat Ematrix=eye<cx_mat>(lag->N,lag->N)*(energy+I*width);
  //cx_mat Ematrix_i=eye<cx_mat>(lag_i->N,lag_i->N)*(energy+I*1.);
  cx_mat Ematrix_i=eye<cx_mat>(lag_i->N,lag_i->N)*(energy+I*width);
  vec basis_a(lag->N);
  vec basis_a_i(lag_i->N);
  vec basis_0_i(lag_i->N);
  cx_vec cv(lag->N);
  cx_vec ccv(lag->N);
  int numpoles,n,indexi,indexj;
  delta=potential->r[2]-potential->r[1];
  if(potential->type=="nloc" || potential->type=="locnloc") numpoles=potential->poles.n_elem;
  for(j=0;j<lag->N;j++)
    {
      // vector of length N with the value of each Lagrange regular function at a:
      basis_a(j)=pow(-1.,lag->N+j+1)/sqrt(lag->a*lag->x[j]*(1-lag->x[j]));

      // vector of length N with the value of each Lagrange irregular function at a2:
      basis_a_i(j)=pow(-1.,lag_i->N+j)*sqrt(lag_i->x[j])/sqrt(lag_i->a*(1-lag_i->x[j]));

      // vector of length N with the value of each Lagrange irregular function at 0:
      basis_0_i(j)=pow(-1,j+1)*sqrt((1.-lag_i->x[j])/(lag_i->a*lag_i->x[j]));
    }
  // Initialization of outgoing (Hp) and ingoing (Hm) Coulomb functions at a (if E>0)
  gsl_sf_coulomb_wave_FG_e(etac,q*lag->a,l,0,&F,&Fp,&G,&Gp,&exp_F,&exp_G);
  Hp=(G.val+I*F.val);
  Hm=(G.val-I*F.val);

  // Initialization of the derivatives of Coulomb functions at a
  Hpp=q*(Gp.val+I*Fp.val);
  Hmp=q*(Gp.val-I*Fp.val);

  // Initialization of outgoing (Hp_i) and ingoing (Hm_i) Coulomb functions at a2
  gsl_sf_coulomb_wave_FG_e(etac,q*lag_i->a2,l,0,&F,&Fp,&G,&Gp,&exp_F,&exp_G);
  Hp_i=(G.val+I*F.val);
  Hm_i=(G.val-I*F.val);

  // Initialization of the derivatives of Coulomb functions at a2
  Hpp_i=q*(Gp.val+I*Fp.val);
  Hmp_i=q*(Gp.val-I*Fp.val);
  // Kinetic energy, Bloch term and energy eigenvalue (regular basis)
  for(i=0;i<lag->N;i++)
    {
      TLmatrix(i,i)=hbarx*((4.*lag->N*lag->N+4.*lag->N+3.0)*lag->x[i]*(1.-lag->x[i])-6.*lag->x[i]+1.)/
        (3.*lag->a*lag->a*(lag->x[i]*lag->x[i])*((1.-lag->x[i])*(1.-lag->x[i])));
      for(j=i+1;j<lag->N;j++)
        {
          part3=pow(-1.,i+j)/(lag->a*lag->a*sqrt(lag->x[i]*lag->x[j]*(1.-lag->x[i])*(1.-lag->x[j])));
          part4=(lag->N*lag->N*1.+lag->N*1.0+1.0+(lag->x[i]+lag->x[j]-2.*lag->x[i]*lag->x[j])/
                 ((lag->x[i]-lag->x[j])*(lag->x[i]-lag->x[j]))-1./(1.-lag->x[i])-1./(1.-lag->x[j]));
          TLmatrix(i,j)=hbarx*part3*part4;
          TLmatrix(j,i)=TLmatrix(i,j);
        }
    }
  // Kinetic energy, Bloch term and energy eigenvalue (irregular basis)
  for(i=0;i<lag_i->N;i++)
    {
      part1=1./(lag_i->a*lag_i->a);
      part2=sqrt(lag_i->x[i]*lag_i->x[i]/((1.-lag_i->x[i])*(1.-lag_i->x[i])));
      bloch=part1*part2*(lag_i->N*(lag_i->N+1.)-(1./(1.-lag_i->x[i])));
      part2=sqrt((1.-lag_i->x[i])*(1.-lag_i->x[i])/(lag_i->x[i]*lag_i->x[i]));
      bloch2=part1*part2*(-lag_i->N*(lag_i->N+1.)+(1./(lag_i->x[i])));
      TLmatrix_i(i,i)=hbarx*((1./(3.*lag_i->a*lag_i->a*lag_i->x[i]*(1.-lag_i->x[i])))*
                             (lag_i->N*lag_i->N+lag_i->N+6.-(2./(lag_i->x[i]*(1.-lag->x[i]))))+bloch-bloch2);
      for(j=i+1;j<lag_i->N;j++)
        {
          part1=pow(-1.,i+j)/(lag_i->a*lag_i->a);
          part2=sqrt(lag_i->x[i]*lag_i->x[j]/((1.-lag_i->x[i])*(1.-lag_i->x[j])));
          bloch=part1*part2*(lag_i->N*(lag_i->N+1.)-(1./(1.-lag_i->x[j])));
          part2=sqrt((1.-lag_i->x[i])*(1.-lag_i->x[j])/(lag_i->x[i]*lag_i->x[j]));
          bloch2=part1*part2*(-lag_i->N*(lag_i->N+1.)+(1./(lag_i->x[j])));
          part3=sqrt(lag_i->x[j]*(1.-lag_i->x[j])/(lag_i->x[i]*(1.-lag_i->x[i])));
          part4=(2.*lag_i->x[i]*lag_i->x[j]+3.*lag_i->x[i]-lag_i->x[j]-4.*lag_i->x[i]*lag_i->x[i])/
            (lag_i->x[i]*(1.-lag_i->x[i])*(lag_i->x[j]-lag_i->x[i])*(lag_i->x[j]-lag_i->x[i]));
          TLmatrix_i(i,j)=hbarx*(bloch+part1*part3*part4-bloch2);
          TLmatrix_i(j,i)=TLmatrix_i(i,j);
        }
    }
  // Potential matrix (multiplied by rj*rj), including centrifugal barrier (regular basis)
  for(i=0;i<lag->N;i++)
    {
      ri=lag->a*lag->x[i];
      // central potential+centrifugal barrier
      Vmatrix(i,i)=potential->pot_reduced(i)+hbarx*l*(l+1.)/(ri*ri);
      if(potential->type=="nloc" || potential->type=="locnloc")
        {
          for(j=0;j<lag->N;j++)
            {
              rj=lag->a*lag->x[j];
              Vmatrix(i,j)+=lag->a*sqrt(lag->w[i]*lag->w[j]/4.)*potential->nlpot_reduced(i,j);
            }
        }
    }
  // Potential matrix (multiplied by rj*rj), including centrifugal barrier (irregular basis)
  for(i=0;i<lag_i->N;i++)
    {
      ri=lag_i->a1+lag_i->a*lag_i->x[i];
      indexi=int(ri/delta)-1;
      if (indexi>=potential->pot.size()) indexi=potential->pot.size()-1;
      potint=potential->pot(indexi);
      Vmatrix_i(i,i)=potint+hbarx*l*(l+1.)/(ri*ri);
      if(potential->type=="nloc" || potential->type=="locnloc")
        {
          for(j=0;j<lag_i->N;j++)
            {
              rj=lag_i->a1+lag_i->a*lag_i->x[j];
              indexj=int(rj/delta)-1;
              if (indexj>=potential->pot.size()) indexj=potential->pot.size()-1;
              potint=potential->nlpot(indexi,indexj);
              Vmatrix_i(i,j)+=lag->a*sqrt(lag->w[i]*lag->w[j]/4.)*potint; // Should this be lag_i? G.S.
            }
        }
    }

  //Green's function in the regular and irregular basis
  Gmatrix=inv(TLmatrix+Vmatrix-Ematrix);
  Gmatrix_i=inv(TLmatrix_i+Vmatrix_i-Ematrix_i);

  // R-matrix in the regular basis (eq. (3.12) DB)
  Rmatrix=hbarx*dot(basis_a.t(),Gmatrix*basis_a)/lag->a;

  //S-matrix for the regular function
  S=(Hm-lag->a*Rmatrix*Hmp)/(Hp-lag->a*Rmatrix*Hpp);

  // Phase shift for the regular function
  phase_shift=-I*log(S)/2.;

  // Normalization of asymptotic waves (see below Eq. (2.19) DB)
  // c_norm=0.5*I*exp(-I*phase_shift);
  c_norm=0.5*I;
  // Phase shift for the irregular function
  phase_shift_i=phase_shift+PI/2.;
  // c_norm_i=-0.5*I*exp(-I*phase_shift_i); // It is unclear why there needs to be a minus sign here
  c_norm_i=-0.5*I; 
  //S-matrix for the irregular function
  S_i=exp(2.*I*phase_shift_i);

  // R_0a (Eq. (19) GP)
  R0a=hbarx*dot(basis_a_i.t(),Gmatrix_i*basis_0_i);

  // R_aa (Eq. (19) GP)
  Raa=hbarx*dot(basis_a_i.t(),Gmatrix_i*basis_a_i);

  //derivative of regular function at a
  up_a=c_norm*(Hmp-S*Hpp);

  //regular function at a
  u_a=c_norm*(Hm-S*Hp);


  //irregular function at a
  utilde_a=c_norm_i*(Hm_i-S_i*Hp_i);

  //derivative of irregular function at a
  utildep_a=c_norm_i*(Hmp_i-S_i*Hpp_i);

  // c coefficients for the regular function (see eq. (3.13) DB )
  c=hbarx*up_a*Gmatrix*basis_a;
  st->c=c;

  // c coefficients for the irregular function
  c_i=hbarx*Gmatrix_i*(utildep_a*basis_a_i-((Raa*utildep_a-utilde_a)/R0a)*basis_0_i);
  st_i->c=c_i;
  complejo wf_as,wf_as_i;
  //  cout<<"phase shift: "<<phase_shift<<endl;
  for(i=0;i<lag->r.size();i++)
    {
      st->r[i]=lag->r[i];
      st_i->r[i]=lag_i->r[i];
      st->wf[i]=0.;
      st_i->wf[i]=0.;
      //      gsl_sf_coulomb_wave_FG_e(etac,q*st->r[i],l,0,&F,&Fp,&G,&Gp,&exp_F,&exp_G);
      //wf_as=exp(I*phase_shift)*(cos(phase_shift)*F.val+sin(phase_shift)*G.val);
      //gsl_sf_coulomb_wave_FG_e(etac,q*st_i->r[i],l,0,&F,&Fp,&G,&Gp,&exp_F,&exp_G);
      //wf_as_i=-sin(phase_shift)*F.val+cos(phase_shift)*G.val;
      for(j=0;j<lag->N;j++)
        {
          st->wf[i]+=c(j)*lag->basis(i,j);
          st_i->wf[i]+=c_i(j)*lag->basis_i(i,j);
        }
      //      misc2<<st->r[i]<<"  "<<real(st->wf[i])<<"  "
      //           <<real(wf_as)<<"  "<<abs(st->wf[i])<<"  "<<abs(wf_as)<<endl;
      //      misc3<<st_i->r[i]<<"  "<<real(st_i->wf[i])
      //           <<"  "<<real(G.val)<<"  "<<abs(st_i->wf[i])<<"  "<<abs(wf_as_i)<<endl;
    }
  for(i=0;i<lag->N;i++)
    {
      st_i->r_reduced[i]=lag->xr[i];
      st->r_reduced[i]=lag->xr[i];
      st_i->wf_reduced[i]=0.;
      st->wf_reduced[i]=c(i)/sqrt(0.5*lag->a*lag->w[i]);
      for(j=0;j<lag->N;j++)
        {
          st_i->wf_reduced[i]+=c_i(j)*lag_i->basis_ir(i,j);
          //          cout<<i<<"  "<<j<<"  "<<lag_i->basis_ir(i,j)<<endl;
        }
      //      misc4<<st->r_reduced[i]<<"  "<<real(st_i->wf_reduced[i])<<"  "<<imag(st_i->wf_reduced[i])
      //            <<"  "<<abs(st_i->wf_reduced[i])<<endl;
      //      misc5<<st_i->r_reduced[i]<<"  "<<real(st_i->wf_reduced[i])<<endl;
    }
  //  exit(0);
  return phase_shift;
}

/**
   Generate positive energy regular and irregular solutions
   computed with the Lagrange mesh method,
   and returns the regular phase shift. Valid for local and non local potentials.
   Potentials have to be defined at the mesh points, defined in the lag object.
   The regular solution is returned in state st. The irregular solution is returned in state st_i.
   The regular Lagrange basis is defined from 0 to lag->a.
   The irregular Lagrange basis is defined from lag->a1 to lag->a2.
   Note that the reduced wafefunctions are defined in the regular Lagrange points,
   both for the regular and the irregular solutions.
   The equation numbers labeled DB correspond to
   P. Descouvemont and D. Baye, Rep. Prog. Phys. 73 (2010) 036301,
   equations labeled GP correspond to my notes. This version also returns the Green's
   function matrix
*/

complejo GreenFunction(double mass,double q1q2, nlpotential *potential,lagrange *lag,
                       lagrange *lag_i,cx_vec &c,cx_vec &c_i,state *st,state *st_i,cx_mat &gf,double width)
{
  double hbarx,central,part1,part2,part3,part4,ri,rj,q,etac,
    exp_F,exp_G,delta_a,bloch,bloch2,nr,ni,energy,delta
    ,regular,scale;
  complejo pot,Rmatrix,Hp,Hm,Hmp,Hpp,Hp_i,Hm_i,Hmp_i,Hpp_i,
    S,S_i,phase_shift,phase_shift_i,factor,vloc
    ,R0a,Raa,utildep_a,utilde_a,up_a,u_a,sum,sum1,sum2,sum3,potint, c_norm, c_norm_i;
  int i,j,l;
  gsl_sf_result F,G,Fp,Gp;
  energy=st->energy;
  if(energy != st_i->energy) {cout<<"ERROR: energy mismatch in GreenFunction"; exit(0);}
  l=st->l;
  if(l != st_i->l) {cout<<"ERROR: angular momentum mismatch in GreenFunction"; exit(0);}
  if(energy==0.) energy=0.000001;
  if(energy<0.) {cout<<"ERROR: energy="<<energy<<"<0 in function GreenFunction"<<endl; exit(0);}
  hbarx=HC*HC/(2.*AMU*mass);
  q=sqrt(energy/hbarx); // momentum
  etac=q1q2*mass*E2HC*AMU/(HC*q); // Sommerfeld parameter
  cx_mat TLmatrix=zeros<cx_mat>(lag->N,lag->N); //Kinetic energy matrix (regular)
  cx_mat Vmatrix=zeros<cx_mat>(lag->N,lag->N); //Potential  matrix (regular)
  cx_mat Gmatrix=zeros<cx_mat>(lag->N,lag->N); //Green's funcion (regular)
  cx_mat G0matrix=zeros<cx_mat>(lag->N,lag->N); //Green's funcion of the free+point Coulomb Hamiltonian
  cx_mat Amatrix=zeros<cx_mat>(lag->N,lag->N); 
  cx_mat invAmatrix=zeros<cx_mat>(lag->N,lag->N);
  cx_mat deltamatrix=zeros<cx_mat>(lag->N,lag->N); 
  cx_mat TLmatrix_i=zeros<cx_mat>(lag_i->N,lag_i->N); //Kinetic energy matrix (irregular)
  cx_mat Vmatrix_i=zeros<cx_mat>(lag_i->N,lag_i->N); //Potential  matrix (irregular)
  cx_mat Gmatrix_i=zeros<cx_mat>(lag_i->N,lag_i->N); //Green's funcion (irregular)
  cx_mat Ematrix=eye<cx_mat>(lag->N,lag->N)*(energy+I*width);
  //cx_mat Ematrix_i=eye<cx_mat>(lag_i->N,lag_i->N)*(energy+I*1.);
  cx_mat Ematrix_i=eye<cx_mat>(lag_i->N,lag_i->N)*(energy+I*width);
  vec basis_a(lag->N);
  vec basis_a_i(lag_i->N);
  vec basis_0_i(lag_i->N);
  cx_vec cv(lag->N);
  cx_vec ccv(lag->N);
  int numpoles,n,indexi,indexj;
  delta=potential->r[2]-potential->r[1];
  if(potential->type=="nloc" || potential->type=="locnloc") numpoles=potential->poles.n_elem;
  for(j=0;j<lag->N;j++)
    {
      rj=lag->a*lag->x[j];
      // vector of length N with the value of each Lagrange regular function at a:
      basis_a(j)=pow(-1.,lag->N+j+1)/sqrt(lag->a*lag->x[j]*(1-lag->x[j]));

      // vector of length N with the value of each Lagrange irregular function at a2:
      basis_a_i(j)=pow(-1.,lag_i->N+j)*sqrt(lag_i->x[j])/sqrt(lag_i->a*(1-lag_i->x[j]));

      // vector of length N with the value of each Lagrange irregular function at 0:
      basis_0_i(j)=pow(-1,j+1)*sqrt((1.-lag_i->x[j])/(lag_i->a*lag_i->x[j]));

      gsl_sf_coulomb_wave_FG_e(etac,q*rj,l,0,&F,&Fp,&G,&Gp,&exp_F,&exp_G);
      regular=F.val;
      deltamatrix(j,j)=lag->a*lag->w[j]/2.;
      for(i=j;i<lag->N;i++)
      {
        ri=lag->a*lag->x[i];
        gsl_sf_coulomb_wave_FG_e(etac,q*ri,l,0,&F,&Fp,&G,&Gp,&exp_F,&exp_G);
        Hp=(G.val+I*F.val);
        G0matrix(i,j)=-lag->a*sqrt(lag->w[i]*lag->w[j]/4.)*(1./hbarx)*regular*Hp/q;
        G0matrix(j,i)=G0matrix(i,j);
      }
    }
    // Ematrix=deltamatrix*(energy+I*width);
  // Initialization of outgoing (Hp) and ingoing (Hm) Coulomb functions at a (if E>0)
  gsl_sf_coulomb_wave_FG_e(etac,q*lag->a,l,0,&F,&Fp,&G,&Gp,&exp_F,&exp_G);
  Hp=(G.val+I*F.val);
  Hm=(G.val-I*F.val);

  // Initialization of the derivatives of Coulomb functions at a
  Hpp=q*(Gp.val+I*Fp.val);
  Hmp=q*(Gp.val-I*Fp.val);

  // Initialization of outgoing (Hp_i) and ingoing (Hm_i) Coulomb functions at a2
  gsl_sf_coulomb_wave_FG_e(etac,q*lag_i->a2,l,0,&F,&Fp,&G,&Gp,&exp_F,&exp_G);
  Hp_i=(G.val+I*F.val);
  Hm_i=(G.val-I*F.val);

  // Initialization of the derivatives of Coulomb functions at a2
  Hpp_i=q*(Gp.val+I*Fp.val);
  Hmp_i=q*(Gp.val-I*Fp.val);
  // Kinetic energy, Bloch term and energy eigenvalue (regular basis)
  for(i=0;i<lag->N;i++)
    {
      TLmatrix(i,i)=hbarx*((4.*lag->N*lag->N+4.*lag->N+3.0)*lag->x[i]*(1.-lag->x[i])-6.*lag->x[i]+1.)/
        (3.*lag->a*lag->a*(lag->x[i]*lag->x[i])*((1.-lag->x[i])*(1.-lag->x[i])));
      for(j=i+1;j<lag->N;j++)
        {
          part3=pow(-1.,i+j)/(lag->a*lag->a*sqrt(lag->x[i]*lag->x[j]*(1.-lag->x[i])*(1.-lag->x[j])));
          part4=(lag->N*lag->N*1.+lag->N*1.0+1.0+(lag->x[i]+lag->x[j]-2.*lag->x[i]*lag->x[j])/
                 ((lag->x[i]-lag->x[j])*(lag->x[i]-lag->x[j]))-1./(1.-lag->x[i])-1./(1.-lag->x[j]));
          TLmatrix(i,j)=hbarx*part3*part4;
          TLmatrix(j,i)=TLmatrix(i,j);
        }
    }
  // Kinetic energy, Bloch term and energy eigenvalue (irregular basis)
  for(i=0;i<lag_i->N;i++)
    {
      part1=1./(lag_i->a*lag_i->a);
      part2=sqrt(lag_i->x[i]*lag_i->x[i]/((1.-lag_i->x[i])*(1.-lag_i->x[i])));
      bloch=part1*part2*(lag_i->N*(lag_i->N+1.)-(1./(1.-lag_i->x[i])));
      part2=sqrt((1.-lag_i->x[i])*(1.-lag_i->x[i])/(lag_i->x[i]*lag_i->x[i]));
      bloch2=part1*part2*(-lag_i->N*(lag_i->N+1.)+(1./(lag_i->x[i])));
      TLmatrix_i(i,i)=hbarx*((1./(3.*lag_i->a*lag_i->a*lag_i->x[i]*(1.-lag_i->x[i])))*
                             (lag_i->N*lag_i->N+lag_i->N+6.-(2./(lag_i->x[i]*(1.-lag->x[i]))))+bloch-bloch2);
      for(j=i+1;j<lag_i->N;j++)
        {
          part1=pow(-1.,i+j)/(lag_i->a*lag_i->a);
          part2=sqrt(lag_i->x[i]*lag_i->x[j]/((1.-lag_i->x[i])*(1.-lag_i->x[j])));
          bloch=part1*part2*(lag_i->N*(lag_i->N+1.)-(1./(1.-lag_i->x[j])));
          part2=sqrt((1.-lag_i->x[i])*(1.-lag_i->x[j])/(lag_i->x[i]*lag_i->x[j]));
          bloch2=part1*part2*(-lag_i->N*(lag_i->N+1.)+(1./(lag_i->x[j])));
          part3=sqrt(lag_i->x[j]*(1.-lag_i->x[j])/(lag_i->x[i]*(1.-lag_i->x[i])));
          part4=(2.*lag_i->x[i]*lag_i->x[j]+3.*lag_i->x[i]-lag_i->x[j]-4.*lag_i->x[i]*lag_i->x[i])/
            (lag_i->x[i]*(1.-lag_i->x[i])*(lag_i->x[j]-lag_i->x[i])*(lag_i->x[j]-lag_i->x[i]));
          TLmatrix_i(i,j)=hbarx*(bloch+part1*part3*part4-bloch2);
          TLmatrix_i(j,i)=TLmatrix_i(i,j);
        }
    }
  // Potential matrix (multiplied by rj*rj), including centrifugal barrier (regular basis)
  for(i=0;i<lag->N;i++)
    {
      ri=lag->a*lag->x[i];
      // central potential+centrifugal barrier
      Vmatrix(i,i)=potential->pot_reduced(i)+hbarx*l*(l+1.)/(ri*ri);
      if(potential->type=="nloc" || potential->type=="locnloc")
        {
          for(j=0;j<lag->N;j++)
            {
              rj=lag->a*lag->x[j];
              Vmatrix(i,j)+=lag->a*sqrt(lag->w[i]*lag->w[j]/4.)*potential->nlpot_reduced(i,j);
            }
        }
    }
  // Potential matrix (multiplied by rj*rj), including centrifugal barrier (irregular basis)
  for(i=0;i<lag_i->N;i++)
    {
      ri=lag_i->a1+lag_i->a*lag_i->x[i];
      indexi=int(ri/delta)-1;
      if (indexi>=potential->pot.size()) indexi=potential->pot.size()-1;
      potint=potential->pot(indexi);
      Vmatrix_i(i,i)=potint+hbarx*l*(l+1.)/(ri*ri);
      if(potential->type=="nloc" || potential->type=="locnloc")
        {
          for(j=0;j<lag_i->N;j++)
            {
              rj=lag_i->a1+lag_i->a*lag_i->x[j];
              indexj=int(rj/delta)-1;
              if (indexj>=potential->pot.size()) indexj=potential->pot.size()-1;
              potint=potential->nlpot(indexi,indexj);
              Vmatrix_i(i,j)+=lag->a*sqrt(lag->w[i]*lag->w[j]/4.)*potint; // Should this be lag_i? G.S.
            }
        } 
    }
      //Green's function in the regular and irregular basis
    Gmatrix=inv(TLmatrix+Vmatrix-Ematrix);
  Gmatrix_i=inv(TLmatrix_i+Vmatrix_i-Ematrix_i);

  // R-matrix in the regular basis (eq. (3.12) DB)
  Rmatrix=hbarx*dot(basis_a.t(),Gmatrix*basis_a)/lag->a;

  //S-matrix for the regular function
  S=(Hm-lag->a*Rmatrix*Hmp)/(Hp-lag->a*Rmatrix*Hpp);

  // Phase shift for the regular function
  phase_shift=-I*log(S)/2.;

  // Normalization of asymptotic waves (see below Eq. (2.19) DB)
  c_norm=0.5*I*exp(-I*phase_shift);

  // Phase shift for the irregular function
  phase_shift_i=phase_shift+PI/2.;
  // c_norm_i=-0.5*I*exp(-I*phase_shift_i); // It is unclear why there needs to be a minus sign here
  // c_norm_i=-0.5*I; 
  c_norm_i=-0.5*exp(-I*phase_shift); 
  // c_norm_i=1.; 


  //S-matrix for the irregular function
  S_i=exp(2.*I*phase_shift_i);

  // R_0a (Eq. (19) GP)
  R0a=hbarx*dot(basis_a_i.t(),Gmatrix_i*basis_0_i);

  // R_aa (Eq. (19) GP)
  Raa=hbarx*dot(basis_a_i.t(),Gmatrix_i*basis_a_i);

  //derivative of regular function at a
  up_a=c_norm*(Hmp-S*Hpp);

  //regular function at a
  u_a=c_norm*(Hm-S*Hp);


  //irregular function at a
  utilde_a=c_norm_i*(Hm_i-S_i*Hp_i);

  //derivative of irregular function at a
  utildep_a=c_norm_i*(Hmp_i-S_i*Hpp_i);

  // c coefficients for the regular function (see eq. (3.13) DB )
  c=hbarx*up_a*Gmatrix*basis_a;
  st->c=c;

  // c coefficients for the irregular function
  c_i=hbarx*Gmatrix_i*(utildep_a*basis_a_i-((Raa*utildep_a-utilde_a)/R0a)*basis_0_i);
  st_i->c=c_i;
  complejo wf_as,wf_as_i,wf_as2;
  for(i=0;i<lag->r.size();i++)
    {
      st->r[i]=lag->r[i];
      st_i->r[i]=lag_i->r[i];
      st->wf[i]=0.;
      st_i->wf[i]=0.;
      gsl_sf_coulomb_wave_FG_e(etac,q*st->r[i],l,0,&F,&Fp,&G,&Gp,&exp_F,&exp_G);
      wf_as_i=(-sin(phase_shift)*F.val+cos(phase_shift)*G.val);
      wf_as=(cos(phase_shift)*F.val+sin(phase_shift)*G.val);  
      for(j=0;j<lag->N;j++)
        {
          st->wf[i]+=c(j)*lag->basis(i,j);
          st_i->wf[i]+=c_i(j)*lag->basis_i(i,j);
        }
    }
  for(i=0;i<lag->N;i++) 
    {
      st_i->r_reduced[i]=lag->xr[i];
      st->r_reduced[i]=lag->xr[i];
      st_i->wf_reduced[i]=0.;
      st->wf_reduced[i]=c(i)/sqrt(0.5*lag->a*lag->w[i]);
      for(j=0;j<lag->N;j++)
        {
          cv(i)+=c_i(j)*lag_i->basis_ir(i,j)*sqrt(0.5*lag->a*lag->w[i]);
        }
      st_i->wf_reduced[i]=cv(i)/sqrt(0.5*lag->a*lag->w[i]);
    }
    for(i=0;i<lag->N;i++)
    {
        ri=lag->a*lag->x[i];
        // gf(i,i)=exp(-I*phase_shift)*(1./hbarx)*c(i)*(cv(i)+I*c(i))/q;
        gf(i,i)=-(1./hbarx)*c(i)*(cv(i)+I*c(i))/q;
        for(j=i;j<lag->N;j++)
        {
            // gf(i,j)=exp(-I*phase_shift)*(1./hbarx)*c(i)*(cv(j)+I*c(j))/q;
            scale=2./(lag->a*lag->w[i]);
            gf(i,j)=-(1./hbarx)*c(i)*(cv(j)+I*c(j))/q;
            gf(j,i)=gf(i,j);
        }
        // misc3<<ri<<"  "<<real(gf(i,i))*scale<<"  "<<imag(gf(i,i))*scale<<"  "<<abs(gf(i,i))*scale<<endl;
    }
  return phase_shift;
}
/**
   Generate positive energy Green's function
   computed with the Lagrange mesh method,
   and returns the regular phase shift. Valid for local and non local potentials.
   Potentials have to be defined at the mesh points, defined in the lag object.
    This version also returns the Green'sfunction matrix
*/

void GreenFunction(double mass,double q1q2, nlpotential *potential,lagrange *lag,
                    int l,double energy, cx_mat &gf,double width)
{
  double hbarx,ri,rj,q,etac,exp_F,exp_G,regular,factor;
  // Coulomb_wave_functions cwf(true,l,1);
  int i,j;
  // l=0;
  complejo Hp,f_val,df_val,g_val,dg_val,
    h_val,dh_val,etacmpx,qcmpx;
  gsl_sf_result F,G,Fp,Gp;
  if(energy==0.) energy=0.000001;
  if(energy<0.) {cout<<"ERROR: energy="<<energy<<"<0 in function GreenFunction"<<endl; exit(0);}
  // energy=-10.;
  hbarx=HC*HC/(2.*AMU*mass);
  q=sqrt(abs(energy)/hbarx); // momentum
  qcmpx=sqrt(complejo(energy/hbarx)); // complex momentum
  etac=q1q2*mass*E2HC*AMU/(HC*q); // Sommerfeld parameter
  etacmpx=q1q2*mass*E2HC*AMU/(HC*qcmpx); // Sommerfeld parameter
  // cout<<energy<<" q: "<<q<<", "<<qcmpx<<"   eta: "<<etac<<", "<<etacmpx<<endl;
  Coulomb_wave_functions cwf(true,l,etacmpx);
  cx_mat Vmatrix=zeros<cx_mat>(lag->N,lag->N); //Potential  matrix 
  cx_mat Gmatrix=zeros<cx_mat>(lag->N,lag->N); //Green's funcion
  cx_mat G0matrix=zeros<cx_mat>(lag->N,lag->N); //Green's funcion of the free+point Coulomb Hamiltonian
  cx_mat Amatrix=zeros<cx_mat>(lag->N,lag->N); 
  cx_mat invAmatrix=zeros<cx_mat>(lag->N,lag->N);
  for(j=0;j<lag->N;j++)
    {
      rj=lag->a*lag->x[j];
      gsl_sf_coulomb_wave_FG_e(etac,q*rj,l,0,&F,&Fp,&G,&Gp,&exp_F,&exp_G);
      regular=F.val;
      cwf.F_dF(qcmpx*rj,f_val,df_val);
      // misc1<<rj<<"  "<<regular<<"  "<<real(f_val)<<"  "<<imag(f_val)<<"  "<<real(g_val)<<"  "<<imag(g_val)<<endl;
      for(i=j;i<lag->N;i++)
      {
        ri=lag->a*lag->x[i];
        gsl_sf_coulomb_wave_FG_e(etac,q*ri,l,0,&F,&Fp,&G,&Gp,&exp_F,&exp_G);
        cwf.H_dH(1,qcmpx*ri,h_val,dh_val);
        Hp=(G.val+I*F.val);
        // gf(i,j)=-lag->a*sqrt(lag->w[i]*lag->w[j]/4.)*(1./hbarx)*regular*Hp/q;
        G0matrix(i,j)=-lag->a*sqrt(lag->w[i]*lag->w[j]/4.)*(1./hbarx)*f_val*h_val/qcmpx;
        G0matrix(j,i)=G0matrix(i,j);
        // gf(j,i)=gf(i,j);
      }
    }
    // exit(0);
  // Potential matrix 
  for(i=0;i<lag->N;i++)
    {
      ri=lag->a*lag->x[i];
      // central potential+centrifugal barrier
      Vmatrix(i,i)=potential->pot_reduced(i)+hbarx*l*(l+1.)/(ri*ri);
      if(potential->type=="nloc" || potential->type=="locnloc")
        {
          for(j=0;j<lag->N;j++)
            {
              rj=lag->a*lag->x[j];
              Vmatrix(i,j)+=lag->a*sqrt(lag->w[i]*lag->w[j]/4.)*potential->nlpot_reduced(i,j);
            }
        }
    }
  Amatrix=(eye<cx_mat>(lag->N,lag->N)-G0matrix*Vmatrix);
  invAmatrix=inv(Amatrix);
  gf=inv(Amatrix)*G0matrix; 
  // Amatrix=G0matrix+G0matrix*Vmatrix*gf;
  // for(i=0;i<lag->N;i++)
  //   {
  //       ri=lag->a*lag->x[i];
  //       factor=2./(lag->a*lag->w[i]);
  //       // misc1<<ri<<"  "<<real(gf(i,i))*factor<<"  "<<imag(gf(i,i))*factor<<"  "<<abs(gf(i,i))*factor<<endl;
  //       // misc2<<ri<<"  "<<real(G0matrix(i,i))*factor<<"  "<<imag(G0matrix(i,i))*factor<<"  "<<abs(G0matrix(i,i))*factor<<endl;
  //   }
    // exit(0);
}
/**
   Generate negative energy Green's function
   computed with the Lagrange mesh method,
   and returns the regular phase shift. Valid for local and non local potentials.
   Potentials have to be defined at the mesh points, defined in the lag object.
    This version also returns the Green'sfunction matrix
*/

void GreenFunctionBound(double mass,double q1q2, nlpotential *potential,lagrange *lag,
                    int l,double energy, cx_mat &gf,double width)
{
  double hbarx,ri,rj,exp_F,exp_G,regular,factor,
      part3,part4;
  int i,j;
  complejo q,etac,f_val,df_val,h_val,dh_val;
  if(energy==0.) energy=-0.000001;
  if(energy>0.) {cout<<"ERROR: energy="<<energy<<"<0 in function GreenFunction"<<endl; exit(0);}
  hbarx=HC*HC/(2.*AMU*mass);
  q=sqrt(complejo(energy/hbarx)); // momentum
  etac=q1q2*mass*E2HC*AMU/(HC*q); // Sommerfeld parameter
  Coulomb_wave_functions cwf(true,l,etac);
  cx_mat TLmatrix=zeros<cx_mat>(lag->N,lag->N); //Kinetic energy matrix (regular)
  cx_mat Vmatrix=zeros<cx_mat>(lag->N,lag->N); //Potential  matrix 
  cx_mat Gmatrix=zeros<cx_mat>(lag->N,lag->N); //Green's funcion
  cx_mat G0matrix=zeros<cx_mat>(lag->N,lag->N); //Green's funcion of the free+point Coulomb Hamiltonian
  cx_mat Ematrix=eye<cx_mat>(lag->N,lag->N)*(energy+I*width);
  cx_mat Amatrix=zeros<cx_mat>(lag->N,lag->N);
  cx_mat invAmatrix=zeros<cx_mat>(lag->N,lag->N);
  // cout<<energy<<" q: "<<q<<"   eta: "<<etac<<endl;
    for(i=0;i<lag->N;i++)
    {
      ri=lag->a*lag->x[i];
      cwf.F_dF(q*ri,f_val,df_val);
      for(j=i;j<lag->N;j++)
        {
          rj=lag->a*lag->x[j];
          cwf.H_dH(1,q*rj,h_val,dh_val);
          G0matrix(i,j)=-lag->a*sqrt(lag->w[i]*lag->w[j]/4.)*(1./hbarx)*f_val*h_val/q;
          G0matrix(j,i)=G0matrix(i,j);
        }
    }
  for(i=0;i<lag->N;i++)
    {
      TLmatrix(i,i)=hbarx*((4.*lag->N*lag->N+4.*lag->N+3.0)*lag->x[i]*(1.-lag->x[i])-6.*lag->x[i]+1.)/
        (3.*lag->a*lag->a*(lag->x[i]*lag->x[i])*((1.-lag->x[i])*(1.-lag->x[i])));
      for(j=i+1;j<lag->N;j++)
        {
          part3=pow(-1.,i+j)/(lag->a*lag->a*sqrt(lag->x[i]*lag->x[j]*(1.-lag->x[i])*(1.-lag->x[j])));
          part4=(lag->N*lag->N*1.+lag->N*1.0+1.0+(lag->x[i]+lag->x[j]-2.*lag->x[i]*lag->x[j])/
                 ((lag->x[i]-lag->x[j])*(lag->x[i]-lag->x[j]))-1./(1.-lag->x[i])-1./(1.-lag->x[j]));
          TLmatrix(i,j)=hbarx*part3*part4;
          TLmatrix(j,i)=TLmatrix(i,j);
        }
    }
  // Potential matrix 
  for(i=0;i<lag->N;i++)
    {
      ri=lag->a*lag->x[i];
      // central potential+centrifugal barrier
      Vmatrix(i,i)=potential->pot_reduced(i)+hbarx*l*(l+1.)/(ri*ri);
      if(potential->type=="nloc" || potential->type=="locnloc")
        {
          for(j=0;j<lag->N;j++)
            {
              rj=lag->a*lag->x[j];
              Vmatrix(i,j)+=lag->a*sqrt(lag->w[i]*lag->w[j]/4.)*potential->nlpot_reduced(i,j);
            }
        }
    }
  // gf=inv(Ematrix-TLmatrix-Vmatrix);
  // for(i=0;i<lag->N;i++)
  //   {
  //       ri=lag->a*lag->x[i];
  //       factor=2./(lag->a*lag->w[i]);
  //       misc1<<ri<<"  "<<real(gf(i,i))*factor<<"  "<<imag(gf(i,i))*factor<<"  "<<abs(gf(i,i))*factor<<endl;
  //   }
    Amatrix=(eye<cx_mat>(lag->N,lag->N)-G0matrix*Vmatrix);
    invAmatrix=inv(Amatrix);
    gf=inv(Amatrix)*G0matrix; 
    // for(i=0;i<lag->N;i++)
    // {
    //     ri=lag->a*lag->x[i];
    //     factor=2./(lag->a*lag->w[i]);
    //     // misc2<<ri<<"  "<<real(gf(i,i))*factor<<"  "<<imag(gf(i,i))*factor<<"  "<<abs(gf(i,i))*factor<<endl;
    // }
    // exit(0);
}

/**
   Generates both negative and positive energy Green's function
   computed in the Lagrange basis from the matrix equation 
   G=(1-G_0V)^{-1} G_0. For negative energies, it is more efficient to just
   invert the Hamiltonian: G=(E-T-V)^{-1}.
  Valid for local and non local potentials.
   Potentials have to be defined at the mesh points, defined in the lag object.
    The Green'sfunction matrix is returned in gf~MeV^{-1}.
*/

void SuperGreen(double mass,double q1q2, nlpotential *potential,lagrange *lag,
                    int l,double en, cx_mat &gf,double width, double rad_coul)
{
  double hbarx,ri,rj,factor,part3,part4;
  int i,j;
  complejo q,etac,f_val,df_val,h_val,dh_val,energy,sum;
  if(en==0.) en=-0.000001;
  hbarx=HC*HC/(2.*AMU*mass);
  energy=complejo(en+I*width);
  q=sqrt(complejo(energy/hbarx)); // momentum
  etac=q1q2*mass*E2HC*AMU/(HC*q); // Sommerfeld parameter
  Coulomb_wave_functions cwf(true,l,etac);
  cx_mat Vmatrix=zeros<cx_mat>(lag->N,lag->N); //Potential  matrix 
  cx_mat G0matrix=zeros<cx_mat>(lag->N,lag->N); //Green's funcion of the free+point Coulomb Hamiltonian
  cx_mat TLmatrix=zeros<cx_mat>(lag->N,lag->N); // Kinetic energy (including centrifugal barrier)
  cx_mat Amatrix=zeros<cx_mat>(lag->N,lag->N); 
  cx_mat Ematrix=eye<cx_mat>(lag->N,lag->N)*energy; 
  cx_mat Imatrix=eye<cx_mat>(lag->N,lag->N);
  for(i=0;i<lag->N;i++)
  {
    ri=lag->a*lag->x[i];
    Vmatrix(i,i)=potential->pot_reduced(i);
    if(potential->type=="nloc" || potential->type=="locnloc")
      {
        for(j=i;j<lag->N;j++)
          {
            rj=lag->a*lag->x[j];
            Vmatrix(i,j)+=lag->a*sqrt(lag->w[i]*lag->w[j]/4.)*potential->nlpot_reduced(i,j);
            Vmatrix(j,i)=Vmatrix(i,j);
          }
      }
    }
  if (en < 0.)
  {
    for(i=0;i<lag->N;i++)
    {
      ri=lag->a*lag->x[i];
      TLmatrix(i,i)=hbarx*((4.*lag->N*lag->N+4.*lag->N+3.0)*lag->x[i]*(1.-lag->x[i])-6.*lag->x[i]+1.)/
        (3.*lag->a*lag->a*(lag->x[i]*lag->x[i])*((1.-lag->x[i])*(1.-lag->x[i])));
      TLmatrix(i,i)+=hbarx*l*(l+1.)/(ri*ri);
      for(j=i+1;j<lag->N;j++)
        {
          part3=pow(-1.,i+j)/(lag->a*lag->a*sqrt(lag->x[i]*lag->x[j]*(1.-lag->x[i])*(1.-lag->x[j])));
          part4=(lag->N*lag->N*1.+lag->N*1.0+1.0+(lag->x[i]+lag->x[j]-2.*lag->x[i]*lag->x[j])/
                  ((lag->x[i]-lag->x[j])*(lag->x[i]-lag->x[j]))-1./(1.-lag->x[i])-1./(1.-lag->x[j]));
          TLmatrix(i,j)=hbarx*part3*part4;
          TLmatrix(j,i)=TLmatrix(i,j);
        }
    }
    gf=inv(Ematrix-TLmatrix-Vmatrix);
    return;
  }
  for(i=0;i<lag->N;i++)
  {
    ri=lag->a*lag->x[i];
    cwf.F_dF(q*ri,f_val,df_val);
    // Remove point Coulomb potential, already included in G0
    Vmatrix(i,i)=Vmatrix(i,i)-E_CUADRADO*q1q2/ri;
    for(j=i;j<lag->N;j++)
      {
        rj=lag->a*lag->x[j];
        cwf.H_dH(1,q*rj,h_val,dh_val);
        G0matrix(i,j)=-lag->a*sqrt(lag->w[i]*lag->w[j]/4.)*(1./hbarx)*f_val*h_val/q;
        G0matrix(j,i)=G0matrix(i,j);
      }
  }
  Amatrix=(Imatrix-G0matrix*Vmatrix);
  gf=inv(Amatrix)*G0matrix;
}




/**
   Generate negative energy regular and irregular solutions
   computed with the Lagrange mesh method,
   and returns the regular phase shift. Valid for local and non local potentials.
   Potentials have to be defined at the mesh points, defined in the lag object.
   The regular solution is returned in state st. The irregular solution is returned in state st_i.
   The regular Lagrange basis is defined from 0 to lag->a.
   The irregular Lagrange basis is defined from lag->a1 to lag->a2.
   Note that the reduced wafefunctions are defined in the regular Lagrange points,
   both for the regular and the irregular solutions.
   The equation numbers labeled DB correspond to
   P. Descouvemont and D. Baye, Rep. Prog. Phys. 73 (2010) 036301,
   equations labeled GP correspond to my notes
*/

complejo GreenFunctionBound(double mass,double q1q2, nlpotential *potential,lagrange *lag,
                            lagrange *lag_i,cx_vec &c,cx_vec &c_i,state *st,state *st_i,cx_mat &Gmatrix, double width)
{
  double hbarx,central,part1,part2,part3,part4,ri,rj,q,etac,
    exp_F,exp_G,delta_a,bloch,bloch2,nr,ni,energy,delta;
  complejo pot,Rmatrix,Rmatrix_i,
    S,S_i,phase_shift,phase_shift_i,factor,vloc
    ,R0a,Raa,utildep_a,utilde_a,up_a,u_a,sum,sum1,sum2,sum3,potint, c_norm, c_norm_i
    ,W,Wp,Wi,Wip,Wx,Wpx,Wix,Wipx;
  int i,j,l;
  energy=st->energy;
  if (width<1.e-3) width=1.e-3;
  if(energy != st_i->energy) {cout<<"ERROR: energy mismatch in GreenFunction"; exit(0);}
  l=st->l;
  if(l != st_i->l) {cout<<"ERROR: angular momentum mismatch in GreenFunction"; exit(0);}
  if(energy==0.) energy=-0.000001;
  hbarx=HC*HC/(2.*AMU*mass);
  q=sqrt(-energy/hbarx); // momentum
  etac=q1q2*mass*E2HC*AMU/(HC*q); // Sommerfeld parameter
  cx_mat TLmatrix=zeros<cx_mat>(lag->N,lag->N); //Kinetic energy matrix (regular)
  cx_mat Vmatrix=zeros<cx_mat>(lag->N,lag->N); //Potential  matrix (regular)
  cx_mat Hmatrix=zeros<cx_mat>(lag->N,lag->N); //Hamiltonian
  cx_mat TLmatrix_i=zeros<cx_mat>(lag_i->N,lag_i->N); //Kinetic energy matrix (irregular)
  cx_mat Vmatrix_i=zeros<cx_mat>(lag_i->N,lag_i->N); //Potential  matrix (irregular)
  cx_mat Gmatrix_i=zeros<cx_mat>(lag_i->N,lag_i->N); //Green's function (irregular)
  cx_mat Ematrix=eye<cx_mat>(lag_i->N,lag_i->N)*(energy+I*width);
  vec basis_a(lag->N);
  vec basis_a_i(lag_i->N);
  vec basis_0_i(lag_i->N);
  cx_vec cv(lag->N);
  cx_vec ccv(lag->N);
  cx_mat eigvecs;
  cx_vec eigvals;
  mat eigen;
  int numpoles,n,indexi,indexj;
  delta=potential->r[2]-potential->r[1];
  if(potential->type=="nloc" || potential->type=="locnloc") numpoles=potential->poles.n_elem;
  for(j=0;j<lag->N;j++)
    {
      // vector of length N with the value of each Lagrange regular function at a:
      basis_a(j)=pow(-1.,lag->N+j+1)/sqrt(lag->a*lag->x[j]*(1-lag->x[j]));

      // vector of length N with the value of each Lagrange irregular function at a2:
      basis_a_i(j)=pow(-1.,lag_i->N+j)*sqrt(lag_i->x[j])/sqrt(lag_i->a*(1-lag_i->x[j]));

      // vector of length N with the value of each Lagrange irregular function at 0:
      basis_0_i(j)=pow(-1,j+1)*sqrt((1.-lag_i->x[j])/(lag_i->a*lag_i->x[j]));
    }
  // Initialization of Wittaker  functions and derivatives at a
  // W=exp(-q*lag->a);
  // Wi=exp(q*lag->a);
  // Wp=-q*W;
  // Wip=q*Wi;

  Wi=exp(-q*lag->a);
  W=exp(q*lag->a);
  Wip=-q*Wi;
  Wp=q*W;

  // Initialization of Wittaker  functions and derivatives at a2
  // Wx=exp(-q*lag_i->a2);
  // Wix=exp(q*lag_i->a2);
  // Wpx=-q*Wx;
  // Wipx=q*Wix;

  Wix=exp(-q*lag_i->a2);
  Wx=exp(q*lag_i->a2);
  Wipx=-q*Wix;
  Wpx=q*Wx;

  // Kinetic energy, Bloch term and energy eigenvalue (regular basis)
  for(i=0;i<lag->N;i++)
    {
      TLmatrix(i,i)=hbarx*((4.*lag->N*lag->N+4.*lag->N+3.0)*lag->x[i]*(1.-lag->x[i])-6.*lag->x[i]+1.)/
        (3.*lag->a*lag->a*(lag->x[i]*lag->x[i])*((1.-lag->x[i])*(1.-lag->x[i])));
      for(j=i+1;j<lag->N;j++)
        {
          part3=pow(-1.,i+j)/(lag->a*lag->a*sqrt(lag->x[i]*lag->x[j]*(1.-lag->x[i])*(1.-lag->x[j])));
          part4=(lag->N*lag->N*1.+lag->N*1.0+1.0+(lag->x[i]+lag->x[j]-2.*lag->x[i]*lag->x[j])/
                 ((lag->x[i]-lag->x[j])*(lag->x[i]-lag->x[j]))-1./(1.-lag->x[i])-1./(1.-lag->x[j]));
          TLmatrix(i,j)=hbarx*part3*part4;
          TLmatrix(j,i)=TLmatrix(i,j);
        }
    }
  // Kinetic energy, Bloch term and energy eigenvalue (irregular basis)
  for(i=0;i<lag_i->N;i++)
    {
      part1=1./(lag_i->a*lag_i->a);
      part2=sqrt(lag_i->x[i]*lag_i->x[i]/((1.-lag_i->x[i])*(1.-lag_i->x[i])));
      bloch=part1*part2*(lag_i->N*(lag_i->N+1.)-(1./(1.-lag_i->x[i])));
      part2=sqrt((1.-lag_i->x[i])*(1.-lag_i->x[i])/(lag_i->x[i]*lag_i->x[i]));
      bloch2=part1*part2*(-lag_i->N*(lag_i->N+1.)+(1./(lag_i->x[i])));
      TLmatrix_i(i,i)=hbarx*((1./(3.*lag_i->a*lag_i->a*lag_i->x[i]*(1.-lag_i->x[i])))*
                             (lag_i->N*lag_i->N+lag_i->N+6.-(2./(lag_i->x[i]*(1.-lag->x[i]))))+bloch-bloch2);
      for(j=i+1;j<lag_i->N;j++)
        {
          part1=pow(-1.,i+j)/(lag_i->a*lag_i->a);
          part2=sqrt(lag_i->x[i]*lag_i->x[j]/((1.-lag_i->x[i])*(1.-lag_i->x[j])));
          bloch=part1*part2*(lag_i->N*(lag_i->N+1.)-(1./(1.-lag_i->x[j])));
          part2=sqrt((1.-lag_i->x[i])*(1.-lag_i->x[j])/(lag_i->x[i]*lag_i->x[j]));
          bloch2=part1*part2*(-lag_i->N*(lag_i->N+1.)+(1./(lag_i->x[j])));
          part3=sqrt(lag_i->x[j]*(1.-lag_i->x[j])/(lag_i->x[i]*(1.-lag_i->x[i])));
          part4=(2.*lag_i->x[i]*lag_i->x[j]+3.*lag_i->x[i]-lag_i->x[j]-4.*lag_i->x[i]*lag_i->x[i])/
            (lag_i->x[i]*(1.-lag_i->x[i])*(lag_i->x[j]-lag_i->x[i])*(lag_i->x[j]-lag_i->x[i]));
          TLmatrix_i(i,j)=hbarx*(bloch+part1*part3*part4-bloch2);
          TLmatrix_i(j,i)=TLmatrix_i(i,j);
        }
    }
  // Potential matrix (multiplied by rj*rj), including centrifugal barrier (regular basis)
  for(i=0;i<lag->N;i++)
    {
      ri=lag->a*lag->x[i];
      // central potential+centrifugal barrier
      Vmatrix(i,i)=potential->pot_reduced(i)+hbarx*l*(l+1.)/(ri*ri);
      if(potential->type=="nloc" || potential->type=="locnloc")
        {
          for(j=0;j<lag->N;j++)
            {
              rj=lag->a*lag->x[j];
              Vmatrix(i,j)+=lag->a*sqrt(lag->w[i]*lag->w[j]/4.)*potential->nlpot_reduced(i,j);
            }
        }
    }
  // Potential matrix (multiplied by rj*rj), including centrifugal barrier (irregular basis)
  for(i=0;i<lag_i->N;i++)
    {
      ri=lag_i->a1+lag_i->a*lag_i->x[i];
      indexi=int(ri/delta)-1;
      if (indexi>=potential->pot.size()) indexi=potential->pot.size()-1;
      potint=potential->pot(indexi);
      Vmatrix_i(i,i)=potint+hbarx*l*(l+1.)/(ri*ri);
      if(potential->type=="nloc" || potential->type=="locnloc")
        {
          for(j=0;j<lag_i->N;j++)
            {
              rj=lag_i->a1+lag_i->a*lag_i->x[j];
              indexj=int(rj/delta)-1;
              if (indexj>=potential->pot.size()) indexj=potential->pot.size()-1;
              potint=potential->nlpot(indexi,indexj);
              Vmatrix_i(i,j)+=lag->a*sqrt(lag->w[i]*lag->w[j]/4.)*potint; // Should this be lag_i? G.S.
            }
        }
    }
  Hmatrix=TLmatrix+Vmatrix-Ematrix;
  eig_gen(eigvals,eigvecs,TLmatrix+Vmatrix);
  eigen=sort(real(eigvals));
  //Green's function in the regular and irregular basis
  Gmatrix=inv(TLmatrix+Vmatrix-Ematrix);
  Gmatrix_i=inv(TLmatrix_i+Vmatrix_i-Ematrix);
  // misc1<<eigen<<endl;

  // R-matrix in the regular basis (eq. (3.12) DB)
  Rmatrix=hbarx*dot(basis_a.t(),Gmatrix*basis_a)/lag->a;

  //S-matrix for the regular function
  S=(Wi-lag->a*Rmatrix*Wip)/(W-lag->a*Rmatrix*Wp);

  // Phase shift for the regular function
  phase_shift=-I*log(S)/2.;

  // Normalization of asymptotic waves (see below Eq. (2.19) DB)
  c_norm=0.5*I*exp(-I*phase_shift);
  //c_norm=1.;


  //S-matrix for the irregular function
  S_i=(Wix-lag->a*Rmatrix_i*Wipx)/(Wx-lag->a*Rmatrix*Wpx);

  // Phase shift for the irregular function
  phase_shift_i=-I*log(S_i)/2.;
  c_norm_i=-0.5*I*exp(-I*phase_shift_i);
  //c_norm_i=1.;


  // R_0a (Eq. (19) GP)
  R0a=hbarx*dot(basis_a_i.t(),Gmatrix_i*basis_0_i);

  // R_aa (Eq. (19) GP)
  Raa=hbarx*dot(basis_a_i.t(),Gmatrix_i*basis_a_i);

  //derivative of regular function at a
  up_a=c_norm*Wp;


  //regular function at a
  u_a=c_norm*W;


  //irregular function at a
  utilde_a=c_norm_i*Wi;

  //derivative of irregular function at a
  utildep_a=c_norm_i*Wip;

  // c coefficients for the regular function (see eq. (3.13) DB )
  c=hbarx*up_a*Gmatrix*basis_a;
  // cout<<c<<endl;
  // exit(0);
  st->c=c;

  // c coefficients for the irregular function
  c_i=hbarx*Gmatrix_i*(utildep_a*basis_a_i-((Raa*utildep_a-utilde_a)/R0a)*basis_0_i);
  st_i->c=c_i;
  complejo wf_as,wf_as_i;

  for(i=0;i<lag->r.size();i++)
    {
      st->r[i]=lag->r[i];
      st_i->r[i]=lag_i->r[i];
      st->wf[i]=0.;
      st_i->wf[i]=0.;
      for(j=0;j<lag->N;j++)
        {
          st->wf[i]+=c(j)*lag->basis(i,j);
          st_i->wf[i]+=c_i(j)*lag->basis_i(i,j);
        }
    }
  for(i=0;i<lag->N;i++)
    {
      st_i->r_reduced[i]=lag->xr[i];
      st->r_reduced[i]=lag->xr[i];
      st_i->wf_reduced[i]=0.;
      st->wf_reduced[i]=c(i)*sqrt(2./(lag->a*lag->w[i]));
      // cout<<st->wf_reduced[i]<<"  "<<c(i)<<"  "<<sqrt(0.5*lag->a*lag->w[i])<<endl;
      for(j=0;j<lag->N;j++)
        {
          st_i->wf_reduced[i]+=c_i(j)*lag_i->basis_ir(i,j);
        }
        // misc2<<st->r_reduced[i]<<"  "<<real(Gmatrix(i,3))<<"  "<<imag(Gmatrix(i,3))<<"  "<<abs(Gmatrix(i,3))<<endl;
    }
    // TestGreen(Hmatrix,lag,Gmatrix,lag->r.size());
    // Normalize(st,lag);
    // Normalize(st_i,lag);
    for(i=0;i<lag->N;i++)
    {
        // misc3<<st->r_reduced[i]<<"  "<<abs(st->wf_reduced[i])<<"  "<<abs(st_i->wf_reduced[i])<<endl;
        Gmatrix(i,i)=(1./hbarx)*st->wf_reduced(i)*(st_i->wf_reduced(i)+I*st->wf_reduced(i))/q;
        for(j=i;j<lag->N;j++)
        {
            Gmatrix(i,j)=(1./hbarx)*st->wf_reduced(i)*(st_i->wf_reduced(j)+I*st->wf_reduced(j))/q;
            Gmatrix(j,i)=Gmatrix(i,j);
        }
        misc4<<st->r_reduced[i]<<"  "<<real(Gmatrix(i,i))<<"  "<<imag(Gmatrix(i,i))<<"  "<<abs(Gmatrix(i,i))<<endl;
    }
    // misc1<<st->energy<<"  "<<imag(Gmatrix(3,3))<<endl;
  return phase_shift;
}


/**
  Generate the Green's function in the Lehmann representation, by summing explicitly over
   the discrete part of the spectrum. Therefore, it is only valid for negative energies. 
   A small default width of 1 keV is introduced, unless overriden by a larger value defined 
   in the input file. The potential is used to define the wavefunctions. The resulting Green's function
   is returned in a r,r' matrix of points in a Lagrange mesh.
*/

void GreenFunctionLehmann(double e,vector <state>& overlaps,lagrange *lag,cx_mat &Gmatrix,double width)
{
  int i,j,n;
  if (width<0.001) width=0.001;
  for (n=0;n<overlaps.size();n++)
  {
    // misc2<<e<<"  "<<n<<"   "<<overlaps[n].energy<<"  "<<(e-overlaps[n].energy)<<endl;
    for (i=0;i<lag->N;i++)
    {
      Gmatrix(i,i)+=overlaps[n].wf_reduced(i)*conj(overlaps[n].wf_reduced(i))/(e-overlaps[n].energy-I*width);
      // misc1<<overlaps[n].r_reduced(i)<<"  "<<real(Gmatrix(i,i))<<"  "<<imag(Gmatrix(i,i))<<endl;
      for (j=i;j<lag->N;j++)
      {
        Gmatrix(i,j)+=overlaps[n].wf_reduced(i)*conj(overlaps[n].wf_reduced(j))/(e-overlaps[n].energy-I*width);
        Gmatrix(j,i)=Gmatrix(i,j);
      }
    }
  }
  // exit(0);
}


/**
Obtains a potential by inverting the Dyson equation, for a given energy
and angular momentum. Everything is in a Lagrange mesh 
*/
void InvertDyson(double mass,double e,int l,cx_mat &Gmatrix,lagrange *lag,nlpotential *V)
{
  int i,j;
  double part3,part4,hbarx,ri;
  hbarx=HC*HC/(2.*AMU*mass);
  cx_mat TLmatrix=zeros<cx_mat>(lag->N,lag->N); //Kinetic energy matrix 
  cx_mat Ematrix=eye<cx_mat>(lag->N,lag->N)*e; 
  cx_mat GLagrange=zeros<cx_mat>(lag->N,lag->N); // Green's function in Lagrange basis
  // Kinetic energy and Bloch term 
  for(i=0;i<lag->N;i++)
  {
    ri=lag->a*lag->x[i];
    TLmatrix(i,i)=hbarx*((4.*lag->N*lag->N+4.*lag->N+3.0)*lag->x[i]*(1.-lag->x[i])-6.*lag->x[i]+1.)/
      (3.*lag->a*lag->a*(lag->x[i]*lag->x[i])*((1.-lag->x[i])*(1.-lag->x[i])));
    // adding centrifugal barrier
    TLmatrix(i,i)+=hbarx*l*(l+1.)/(ri*ri);
    for(j=i+1;j<lag->N;j++)
      {
        part3=pow(-1.,i+j)/(lag->a*lag->a*sqrt(lag->x[i]*lag->x[j]*(1.-lag->x[i])*(1.-lag->x[j])));
        part4=(lag->N*lag->N*1.+lag->N*1.0+1.0+(lag->x[i]+lag->x[j]-2.*lag->x[i]*lag->x[j])/
                ((lag->x[i]-lag->x[j])*(lag->x[i]-lag->x[j]))-1./(1.-lag->x[i])-1./(1.-lag->x[j]));
        TLmatrix(i,j)=hbarx*part3*part4;
        TLmatrix(j,i)=TLmatrix(i,j);
      }
  }
  for(i=0;i<lag->N;i++)
  {
    GLagrange(i,i)=Gmatrix(i,i);
    for(j=0;j<lag->N;j++)
      {
        GLagrange(i,j)+=lag->a*sqrt(lag->w[i]*lag->w[j]/4.)*Gmatrix(i,j);
      }
  }
  V->nlpot_reduced=Ematrix-TLmatrix-inv(GLagrange);
  for(i=0;i<lag->N;i++)
  {
    for(j=0;j<lag->N;j++)
      {
        V->nlpot_reduced(i,j)=V->nlpot_reduced(i,j)/(lag->a*sqrt(lag->w[i]*lag->w[j]));
      }
  }
}

// void DysonIterator(cx_mat &Gmatrix,cx_mat &Gmatrix_0,nlpotential *V,int iter)










/** Lagrange basis initializer, from 0 to a
 */
void lagrange::LagrangeBasis()
{
  const double EPS=1.0e-10;
  int m,j,i;
  double z1,z,pp,p3,p2,p1,value,val,val_i;
  double F[N+1],dF[N+1];
  a1=0.;
  a2=a;
  m=(N+1)/2;  
  for (i=0;i<m;i++) {
    z=cos(PI*(i+0.75)/(N+0.5));
    do {
      p1=1.0;
      p2=0.0;
      for (j=0;j<N;j++) {
        p3=p2;
        p2=p1;
        p1=((2.0*j+1.0)*z*p2-j*p3)/(j+1);
      }
      pp=N*(z*p1-p2)/(z*z-1.0);
      z1=z;
      z=z1-p1/pp;
    } while (fabs(z-z1) > EPS);
    x[i]=(-z+1.0)/2.0;
    x[N-1-i]=(z+1.0)/2.0;
    w[i]=2./((1.0-z*z)*pp*pp);
    w[N-1-i]=w[i];
  }
  for(i=0;i<x.size();i++)
    {
      xr[i]=a*x[i];
    }
  for(m=0;m<r.size();m++)
    {
      value=2.*r[m]/a-1.;
      if (value>1.) value=1.;
      if (value<-1.) value=-1.;
      gsl_sf_legendre_Pl_deriv_array(N,value,F,dF);
      for(i=1;i<=N;i++)
        {
          val=(2.*r[m]/a)*dF[N]-a*x[i-1]*F[N]/(r[m]-a*x[i-1]);
          val_i=(2./a)*dF[N]-F[N]/(r[m]-a*x[i-1]);
          basis(m,i-1)= pow(-1.0,N+i)*(r[m]/(a*x[i-1]))*sqrt(a*x[i-1]*(1.-x[i-1]))*F[N]/(r[m]-a*x[i-1]);
          basis_i(m,i-1)= pow(-1.0,N+i)*sqrt(a*x[i-1]*(1.-x[i-1]))*F[N]/(r[m]-a*x[i-1]);
          del_basis(m,i-1)= pow(-1.0,N+i)*sqrt(a*x[i-1]*(1.-x[i-1]))*val/(a*x[i-1]*(r[m]-a*x[i-1]));
          del_basis_i(m,i-1)= pow(-1.0,N+i)*sqrt(a*x[i-1]*(1.-x[i-1]))*val_i/(r[m]-a*x[i-1]);
        }
    }
}


/** Lagrange basis initializer from initial to initial+a
 */
void lagrange::LagrangeBasis(double initial)
{

  const double EPS=1.0e-10;
  int m,j,i;
  double z1,z,pp,p3,p2,p1,value,value_i,val,val_i,pos;
  double F[N+1],dF[N+1];
  double F_i[N+1],dF_i[N+1];
  a1=initial;
  a2=initial+a;
  m=(N+1)/2;
  for (i=0;i<m;i++) {
    z=cos(PI*(i+0.75)/(N+0.5));
    do {
      p1=1.0;
      p2=0.0;
      for (j=0;j<N;j++) {
        p3=p2;
        p2=p1;
        p1=((2.0*j+1.0)*z*p2-j*p3)/(j+1);
      }
      pp=N*(z*p1-p2)/(z*z-1.0);
      z1=z;
      z=z1-p1/pp;
    } while (fabs(z-z1) > EPS);
    x[i]=(-z+1.0)/2.0;
    x[N-1-i]=(z+1.0)/2.0;
    w[i]=2./((1.0-z*z)*pp*pp);
    w[N-1-i]=w[i];
  }
  for(m=0;m<N;m++)
    {
      xr[m]=a1+a*x[m];
      pos=a*x[m];
      value_i=(2.*(pos-a1)-a)/a;
      if (value_i>1.) value=1.;
      if (value_i<-1.) value=-1.;
      if(pos>a1) gsl_sf_legendre_Pl_deriv_array(N,value_i,F,dF);
      for(i=1;i<=N;i++)
        {
          basis_ir(m,i-1)=0.;
          if(pos>a1) basis_ir(m,i-1)= pow(-1.0,N+i)*sqrt(a*x[i-1]*(1.-x[i-1]))*F[N]/(pos-a*x[i-1]-a1);
        }
    }
  for(m=0;m<r.size();m++)
    {
      value=2.*r[m]/a-1.;
      value_i=(2.*(r[m]-a1)-a)/a;
      if (value>1.) value=1.;
      if (value<-1.) value=-1.;
      if (value_i>1.) value_i=1.;
      if (value_i<-1.) value_i=-1.;
      gsl_sf_legendre_Pl_deriv_array(N,value,F,dF);
      gsl_sf_legendre_Pl_deriv_array(N,value_i,F_i,dF_i);
      for(i=1;i<=N;i++)
        {
          val=(2.*r[m]/a)*dF[N]-a*x[i-1]*F[N]/(r[m]-a*x[i-1]);
          val_i=(2./a)*dF_i[N]-F_i[N]/(r[m]-a*x[i-1]-a1);
          basis(m,i-1)= pow(-1.0,N+i)*(r[m]/(a*x[i-1]))*sqrt(a*x[i-1]*(1.-x[i-1]))*F[N]/(r[m]-a*x[i-1]);
          basis_i(m,i-1)= pow(-1.0,N+i)*sqrt(a*x[i-1]*(1.-x[i-1]))*F_i[N]/(r[m]-a*x[i-1]-a1);
          del_basis(m,i-1)= pow(-1.0,N+i)*sqrt(a*x[i-1]*(1.-x[i-1]))*val/(a*x[i-1]*(r[m]-a*x[i-1]));
          del_basis_i(m,i-1)= pow(-1.0,N+i)*sqrt(a*x[i-1]*(1.-x[i-1]))*val_i/(r[m]-a*x[i-1]-a1);
        }
      r[m]=r[m]+a1;
    }
}

/**
   Reduced non-local potential in coordinate
   space
*/
void PolarPotential(double energy,lagrange *lag,nlpotential *v)
{
  int numpoles,n,i,j;
  numpoles=v->poles.n_elem;
  for(i=0;i<lag->N;i++)
    {
      v->nlpot_reduced(i,i)=v->pot_reduced(i);
      misc5<<v->overlaps[1].r_reduced[i]<<"  "<<v->overlaps[1].wf_reduced[i]<<endl;
      for(j=0;j<lag->N;j++)
        {
          if(i!=j) v->nlpot_reduced(i,j)=0.;
          for(n=0;n<numpoles;n++)
            {
              v->nlpot_reduced(i,j)-=1./(energy-v->poles(n))*
                conj(v->overlaps[n].wf_reduced(i))*v->overlaps[n].wf_reduced(j);
              // if (i==3 && j==4) cout<<n<<"  "<<v->overlaps[n].wf_reduced(i)<<"  "<<v->overlaps[n].wf_reduced(j)
              //   <<"  "<<v->nlpot_reduced(i,j)<<"  "<<v->poles(n)<<"\n";
            }
        }
    }
}

/**
   Non-local potential in coordinate
   space
*/
void PolarPotential(double energy,nlpotential *v)
{
  int numpoles,n,i,j,points;
  numpoles=v->poles.n_elem;
  points=v->r.n_elem;
  for(i=0;i<points;i++)
    {
      v->nlpot(i,i)=v->pot(i);
      for(j=0;j<points;j++)
        {
          if(i!=j) v->nlpot(i,j)=0.;
          for(n=0;n<numpoles;n++)
            {
              v->nlpot(i,j)-=1./(energy-v->poles(n))*
                conj(v->overlaps[n].wf(i))*v->overlaps[n].wf(j);
            }
        }
    }
}


/**
 //   Expand wave function in coordinate space given
 //   the Lagrange expansion coefficients
 */
void Expand(state *st,lagrange *lag)
{
  int i,j;
  double r;
  st->radius=lag->a;
  for(i=0;i<lag->r.size();i++)
    {
      r=lag->r[i];
      st->wf(i)=0.;
      st->r(i)=r;
      for(j=0;j<lag->N;j++)
        {
          st->wf(i)+=st->c(j)*lag->basis(i,j);
        }
    }
}

/**
 //   Expand wave function in coordinate space given
 //   the Lagrange expansion coefficients
 */
void Expand(state *st,lagrange *lag,cx_vec c)
{
  int i,j;
  double r;
  st->radius=lag->a;
  for(i=0;i<lag->r.size();i++)
    {
      r=lag->r[i];
      st->wf(i)=0.;
      st->r(i)=r;
      for(j=0;j<lag->N;j++)
        {
          st->wf(i)+=c(j)*lag->basis(i,j);
        }
    }
}



/**
 //   Expand wave function in coordinate space given
 //   the irregular Lagrange expansion coefficients c
 */
void Expand_i(state *st,lagrange *lag,cx_vec c)
{
  int i,j;
  double r;
  st->radius=lag->a2;
  for(i=0;i<lag->r.size();i++)
    {
      r=lag->r[i]-lag->a1;
      st->wf(i)=0.;
      st->r(i)=r;
      for(j=0;j<lag->N;j++)
        {
          st->wf(i)+=c(j)*lag->basis_i(i,j);
        }
    }
}


/**
 //   Expand potential matrix in dense grid
 // given the matrix elements in the
 // reduced (Lagrange) points
 */
void Expand(nlpotential *V,lagrange *lag)
{
  int i,j,n, m;
  V->radius=lag->a;
  for(i=0;i<lag->r.size();i++)
    {
      V->r(i)=lag->r[i];
      for(j=0;j<lag->r.size();j++)
        {
          V->nlpot(i,j)=0.;
          for(n=0;n<lag->N;n++)
            {
              for (m=0;m<lag->N;m++)
                {
                  V->nlpot(i,j)+=V->nlpot_reduced(n,m)*lag->basis(i,n)
                    *lag->basis(j,m)/(lag->a*sqrt(lag->w[n]*lag->w[m]/4.));
                }
            }
        }
    }
}




/**
   Writes r and f(r) to file
   version for real f
*/
void Write(vec r,vec f,ofstream *file)
{
  int n;
  for(n=0;n<r.n_elem;n++)
    {
      *file<<r(n)<<"  "<<f(n)<<"\n";
    }
}

/**
   Writes r and f(r,r) to file
*/
void WriteDiagonal(vec r,cx_mat f,ofstream *file)
{
  int n;
  for(n=0;n<r.n_elem;n++)
    {
      *file<<r(n)<<"  "<<real(f(n,n))<<"  "<<imag(f(n,n))<<"  "<<abs(f(n,n))<<"\n";
    }
}


/**
   Writes r,r', and f(r,r') to file
*/
void Write(vec r,cx_mat f,ofstream *file)
{
  int n,m,count;
  count=0;
  for(m=0;m<r.n_elem;m++)
    {
      for(n=0;n<r.n_elem;n++)
        {
          *file<<r(n)<<"  "<<r(m)<<"  "<<real(f(n,m))<<"  "<<imag(f(n,m))
               <<"  "<<abs(f(n,m))<<"  "<<count<<"\n";
          // if(n!=m) *file<<r(n)<<"  "<<r(m)<<"  "<<real(f(n,m))<<"\n";
          // if(n==m && n>0) *file<<r(n)<<"  "<<r(m)<<"  "<<real(f(n-1,m))<<"\n";
          // if(n==m && n==0) *file<<r(n)<<"  "<<r(m)<<"  "<<real(f(n+1,m))<<"\n";
          count++;
        }
    }
  cout<<count<<" elements written file "<<endl;
  output<<count<<" elements written in file "<<endl;
}


/**
   Writes r and f(r) to file
   version for complex f
*/
void Write(vec r,cx_vec f,ofstream *file)
{
  int n;
  for(n=0;n<r.n_elem;n++)
    {
      // cout<<r(n)<<"  "<<real(f(n))<<"  "<<imag(f(n))
      //      <<"  "<<abs(f(n))<<"\n";
      *file<<r(n)<<"  "<<real(f(n))<<"  "<<imag(f(n))
           <<"  "<<abs(f(n))<<"\n";
      // misc1<<r(n)<<"  "<<real(f(n))<<"  "<<imag(f(n))
      //      <<"  "<<abs(f(n))<<"\n";
    }
}


/**
   Computes the absotption of state st due to the
   imaginary part of potential v
*/
double Absorption(state *st,nlpotential *v,double mass,lagrange *lag)
{
  int i,j,dim;
  static int e;
  e++;
  double k,a,fm2tomb=10.;
  complejo sum,sum_loc;
  k=sqrt(2.*mass*AMU*abs(st->energy))/HC;
  a=8.*PI*mass*AMU/(HC*HC*k*k*k);
  // cout<<k<<endl;
  // exit(0);
  dim=st->r_reduced.n_elem;
  sum=0.;
  sum_loc=0.;
  for(i=0;i<dim;i++)
    {
      sum_loc+=fm2tomb*a*conj(st->wf_reduced(i))*imag(v->pot_reduced(i))*st->wf_reduced(i)
      *v->r_reduced[i]*v->r_reduced[i]*lag->a*lag->w[i]/2.;   
      for(j=0;j<dim;j++)
        {
          sum+=fm2tomb*a*conj(st->wf_reduced(i))*imag(v->nlpot_reduced(i,j))*st->r_reduced[i]*st->r_reduced[j]*
            st->wf_reduced(j)*lag->w[i]*lag->w[j];
          //  cout<<sum<<"  "<<st->r_reduced[i]<<"  "<<st->wf_reduced(i)<<"  "<<imag(v->nlpot_reduced(i,j))<<"\n";
        }
    }
    //exit(0);
  return abs(sum+sum_loc);
}


void Converge(nlpotential *v,const nlpotential *coup,int iter,lagrange *lag)
{
  int numpoles,n,m;
  optical Uopt(v->r.n_elem,v->radius);
  numpoles=v->poles.n_elem;
  complejo phase_shift;
  cx_vec c;
  Uopt.r_reduced=v->r_reduced;
  Uopt.pot_reduced=v->pot_reduced;
  c.zeros(lag->N);
  for(n=0;n<numpoles;n++)
    {
      v->overlaps[n].GenScatt(1.,0.,&Uopt,lag,c);
      v->overlaps[n].wf_reduced=v->overlaps[n].wf_reduced%coup->pot_reduced;
    }
  for(n=0;n<iter;n++)
    {
      for(m=0;m<numpoles;m++)
        {
          phase_shift=v->overlaps[m].GenScatt(1.,0.,v,lag,c);
          //cout<<v->overlaps[m].wf_reduced[3]<<"\n";
          v->overlaps[m].wf_reduced=v->overlaps[m].wf_reduced%coup->pot_reduced;
        }
    }
  //cout<<v->overlaps[1].wf_reduced[3]<<"\n";
}



/**
   Reads the potentials from parameter file
*/
int ReadPotentials(char *s,const char key[100],vector <optical> &pot,
                   ifstream *fp,int points,int lagpoints,double radius)
{
  int l,r,i,l2,l3,id;
  const char fin[]="Potentials-End";
  const char flag[]="***************";
  char aux[500]="\0";
  l = strlen(key);
  l2 = strlen(fin);
  l3 = strlen(flag);
  double V,W,Vso,Wso,Wr,Wd,radV,radW,radcoul,
    aV,aW,radso,aso,radWd,aWd;
  i=0;
  if (!strncmp(s,key,l))
    {
      while(strncmp(aux,fin,l2))
        {
          fp->getline(aux,500);
          ReadParD(aux,"id",&(id));
          ReadParF(aux,"RealVolume",&(V));
          ReadParF(aux,"ImaginaryVolume",&(W));
          ReadParF(aux,"RealSpinOrbit",&(Vso));
          ReadParF(aux,"ImaginarySpinOrbit",&(Wso));
          ReadParF(aux,"RealSurface",&(Wr));
          ReadParF(aux,"ImaginarySurface",&(Wd));
          ReadParF(aux,"RadiusRealVolume",&(radV));
          ReadParF(aux,"RadiusImaginaryVolume",&(radW));
          ReadParF(aux,"RadiusCoulomb",&(radcoul));
          ReadParF(aux,"DifusivityRealVolume",&(aV));
          ReadParF(aux,"DifusivityImaginaryVolume",&(aW));
          ReadParF(aux,"RadiusSpinOrbit",&(radso));
          ReadParF(aux,"DifusivitySpinOrbit",&(aso));
          ReadParF(aux,"RadiusImaginarySurface",&(radWd));
          ReadParF(aux,"DifusivityImaginarySurface",&(aWd));
          if(!strncmp(aux,flag,3))
            {
              pot.push_back(optical(points,radius,lagpoints));
              pot[i].id=id;
              pot[i].V=V;
              pot[i].W=W;
              pot[i].Vso=Vso;
              pot[i].Wso=Wso;
              pot[i].Wr=Wr;
              pot[i].Wd=Wd;
              pot[i].radV=radV;
              pot[i].radW=radW;
              pot[i].radcoul=radcoul;
              pot[i].aV=aV;
              pot[i].aW=aW;
              pot[i].radso=radso;
              pot[i].aso=aso;
              pot[i].radWd=radWd;
              pot[i].aWd=aWd;
              i++;
            }
        }
      cout<<i<<" Potentials have been read"<<endl;
      fflush(stdout);
      return i;
    }
  return 0;
}
/**
   Reads decimal number
*/
void ReadParD(char *s,const char key[20], int *par)
{
  int l,r;
  l = strlen(key);
  if (!strncmp(s,key,l))
    {
      r = sscanf(s,"%*s %d",par);
      if (r<1) { fprintf(stderr,"ERROR: can't read  %s in parameters file\n",key); exit(1); }
    }
  fflush(stderr);
}


/**
   Reads boolean variable
*/
void ReadParD(char *s,const char key[20], bool *par)
{
  int l,r;
  char* x;
  string str(s);
  l = strlen(key);
  if (!strncmp(s,key,l))
    {
      r = sscanf(s,"%*s %s",x);
      if (r<1) { fprintf(stderr,"%s ",key); *x='\0'; }
      if ((!strncmp(x,"true",strlen("true"))) || (!strncmp(x,"1",strlen("1")))) *par=true;
      else if ((!strncmp(x,"false",strlen("false"))) || (!strncmp(x,"0",strlen("0")))) *par=false;
      else {
        cout<<"Error: "<<str.substr(0,l)<<" has to be true, 1, false, or 0"<<endl;
      }
    }
  fflush(stderr);
}


/**
   Reads float
*/
void ReadParF(char *s,const char key[20],double *par)
{
  int l,r;

  l = strlen(key);
  if (!strncmp(s,key,l))
    {
      r = sscanf(s,"%*s %lf",par);
      if (r<1) { fprintf(stderr,"ERROR: can't read  %s in parameters file\n",key); exit(1); }
    }
  fflush(stderr);
}
/**
   Reads char
*/
void ReadParS(char *s,const char key[20], char *par)
{
  int l,r;

  l = strlen(key);
  if (!strncmp(s,key,l))
    {
      r = sscanf(s,"%*s %s",par);
      if (r<1) { fprintf(stderr,"%s ",key); *par='\0'; }
    }
  fflush(stderr);
}

/**
   Reads  string
*/
void ReadParStr(string s,const char key[20], string& par)
{
  istringstream istr(s);
  string str;
  int count;
  count=0;
  while(istr>>str) { ++count;}
  istr.clear();
  istr.seekg(0);
  istr>>str;
  if (str==key)
    {
      if(count>1)
        {
          istr>>str;
          par=str;
        }
    }
}

/**
   Writes the potential according to the Woods-Saxon parameters
   in the radial grid
*/
void optical::Fill(int points,double radius)
{
  int n;
  double delta_r,R0,RW,RWd;
  delta_r=radius/double(points);
  // misc1<<" Masses "<<"  "<<Atarget<<" "<<Aprojectile<<"\n";
  if (Aprojectile < 5) 
  {
    R0=radV*pow(Atarget,0.333333333333);
    RW=radW*pow(Atarget,0.333333333333);
    RWd=radWd*pow(Atarget,0.333333333333);
    radcoul=radcoul*pow(Atarget,0.333333333333);
  }
  if (Atarget < 5)
  {
    R0=radV*pow(Aprojectile,0.333333333333);
    RW=radW*pow(Aprojectile,0.333333333333);
    RWd=radWd*pow(Aprojectile,0.333333333333);
    radcoul=radcoul*pow(Aprojectile,0.333333333333);
  } 
  if ((Atarget > 4) && (Aprojectile > 4)) 
  {
    R0=radV*(pow(Aprojectile,0.333333333333)+pow(Atarget,0.333333333333));
    RW=radW*(pow(Aprojectile,0.333333333333)+pow(Atarget,0.333333333333));
    RWd=radWd*(pow(Aprojectile,0.333333333333)+pow(Atarget,0.333333333333));
    radcoul=radcoul*(pow(Aprojectile,0.333333333333)+pow(Atarget,0.333333333333));
  }
  for(n=0;n<points;n++)
    {
      r(n)=delta_r*(n+1.);
      Nuclear(n)=-V/(1.+exp((r(n)-R0)/aV))-I*W/
        (1.+exp((r(n)-RW)/aW))-4.*I*Wd*
        exp((r(n)-RWd)/aWd)/((1.+exp((r(n)-RWd)/aWd))
                               *(1.+exp((r(n)-RWd)/aWd)))
        -Wr*exp((r(n)-R0)/aV)/((1.+exp((r(n)-R0)/aV))
                                 *(1.+exp((r(n)-R0)/aV)));
    // misc1<<r(n)<<"  "<<Nuclear(n)<<" "<<R0<<" "<<RW<<" "<<RWd<<"\n";
    }
  pot=Nuclear;
}

/**
   Writes the reduced potential according to the Woods-Saxon parameters
   in the Lagrange grid
*/
void optical::Fill(lagrange *lag)
{
  int n;
  double delta_r,R0,RW,RWd;
  // misc1<<" Masses in Lag"<<"  "<<Atarget<<" "<<Aprojectile<<"\n";
  if (Aprojectile < 5) 
  {
    R0=radV*pow(Atarget,0.333333333333);
    RW=radW*pow(Atarget,0.333333333333);
    RWd=radWd*pow(Atarget,0.333333333333);
    radcoul=radcoul*pow(Atarget,0.333333333333);
  }
  if (Atarget < 5)
  {
    R0=radV*pow(Aprojectile,0.333333333333);
    RW=radW*pow(Aprojectile,0.333333333333);
    RWd=radWd*pow(Aprojectile,0.333333333333);
    radcoul=radcoul*pow(Aprojectile,0.333333333333);
  } 
  if ((Atarget > 4) && (Aprojectile > 4)) 
  {
    R0=radV*(pow(Aprojectile,0.333333333333)+pow(Atarget,0.333333333333));
    RW=radW*(pow(Aprojectile,0.333333333333)+pow(Atarget,0.333333333333));
    RWd=radWd*(pow(Aprojectile,0.333333333333)+pow(Atarget,0.333333333333));
    radcoul=radcoul*(pow(Aprojectile,0.333333333333)+pow(Atarget,0.333333333333));
  }
  for(n=0;n<lag->N;n++)
    {
      r_reduced(n)=lag->x[n]*lag->a;
      pot_reduced(n)=-V/(1.+exp((r_reduced(n)-R0)/aV))-I*W/
        (1.+exp((r_reduced(n)-RW)/aW))-4.*I*Wd*
        exp((r_reduced(n)-RWd)/aWd)/((1.+exp((r_reduced(n)-RWd)/aWd))
                               *(1.+exp((r_reduced(n)-RWd)/aWd)))
        -Wr*exp((r_reduced(n)-R0)/aV)/((1.+exp((r_reduced(n)-R0)/aV))
                                 *(1.+exp((r_reduced(n)-R0)/aV)));
      // misc1<<r_reduced(n)<<"  "<<pot_reduced(n)<<" "<<V/(1.+exp((r(n)-R0)/aV))<<" "<<V<<" "<<aV<<"\n";
    }
}


/**
 // Computes elastic cross section from the phase shifts
 // contained in the vector phase_shift. The vector theta
 contains the set of angles, and the vector cx the corresponding
 cross sections. The vector cxr contains the ratio to Rutherford cross
 sections.
*/
void elastic_cross(double k,cx_vec phase_shift,vec& cx,vec& theta,
                   double mass,double q1q2,vec& cxr)
{
  int n,l,lmax;
  lmax=phase_shift.size();
  double deltath,costheta,eta;
  double* deltacoul = new double[lmax];
  eta=q1q2*E2HC*mass*AMU/(HC*k);
  cx_mat partial(phase_shift.size(),cx.size());
  cx_vec fc(cx.size());
  complejo f;
  deltath=PI/cx.size();
  cout<<"number of theta points: "<<cx.size()<<"\n";
  cout<<"number of  phase shifts: "<<lmax<<"\n";
  for (n=0;n<cx.size();n++)
    {
      theta(n)=(n+1)*deltath;
    }
  for (l = 0; l < lmax; l++) {
    deltacoul[l] = deltac(l, eta);
  }
  fcoul(theta,fc,eta,theta.size(),k);
  for (n=0;n<cx.size();n++)
    {
      costheta=cos(theta(n));
      theta(n)=theta(n)*180./PI;
      cx(n)=0.;
      f=0.;
      for(l=0;l<lmax;l++)
        {
          partial(l,n)=(1./(2.*I*k))*(2*l+1.)*(exp(2.*I*phase_shift[l])-1.)*exp(2.*I
                                                                                *deltacoul[l])*gsl_sf_legendre_Pl(l,costheta);
          f+=(1./(2.*I*k))*(2*l+1.)*(exp(2.*I*phase_shift[l])-1.)*exp(2.*I
                                                                      *deltacoul[l])*gsl_sf_legendre_Pl(l,costheta);
        }
      f+=fc(n);
      /* Factor of 10 converts to mb */
      cx(n)=abs(f)*abs(f)*10.;
      cxr(n)=cx(n)/(abs(fc(n))*abs(fc(n))*10.);
    }
  delete[] deltacoul;
}


/**
   Compute the overlaps corresponding to the poles
*/
void SetOverlaps(const cx_vec poles,vector <state>& overlaps,optical mean_field,
                 optical coupling,lagrange lag,cx_vec c)
{
  int n;
  for(n=0;n<poles.size();n++)
    {
      overlaps[n].GenScatt(1.,0.,&mean_field,&lag,c);
      overlaps[n].wf_reduced=overlaps[n].wf_reduced%coupling.pot_reduced;
      overlaps[n].wf=overlaps[n].wf%coupling.pot;
    }
}


/**
 // l-dependent Green's function calculated
 // in the Lehmann representation. Testing version
 */
void LittleGl(double mass,double q1q2, nlpotential *potential,lagrange *lag,cx_mat &g,
              double energy,int l,const int test)
{
  double hbarx,central,part1,part2,part3,part4,ri,rj,q,etac,
    exp_F,exp_G,delta_a,bloch,nr,ni,eres,gammares;
  complejo pot,Rmatrix,Hp,Hm,Hmp,Hpp,S,phase_shift,factor,vloc
    ,up_a,u_a,sum,sum1,sum2,sum3;
  int e_points,e_lagpoints;
  double e_box,en;
  e_points=10;
  e_lagpoints=50;
  e_box=60;
  int i,j;
  gsl_sf_result F,G,Fp,Gp;
  //lagrange lag_e(e_points,e_lagpoints,e_box);
  //lag_e.LagrangeBasis();
  eres=0.;
  gammares=0.5;
  if(energy==0.) energy=0.000001;
  hbarx=HC*HC/(2.*AMU*mass);
  q=sqrt(energy/hbarx); // momentum
  etac=q1q2*mass*E2HC*AMU/(HC*q); // Sommerfeld parameter
  cx_mat TLmatrix=zeros<cx_mat>(lag->N,lag->N); //Kinetic energy matrix (regular)
  cx_mat Vmatrix=zeros<cx_mat>(lag->N,lag->N); //Potential  matrix
  cx_mat Gmatrix=zeros<cx_mat>(lag->N,lag->N); //Green's funcion (regular)
  cx_mat Ematrix=eye<cx_mat>(lag->N,lag->N)*energy;
  cx_mat g1=zeros<cx_mat>(lag->N,lag->N)*energy;
  cx_mat g2=zeros<cx_mat>(lag->N,lag->N)*energy;
  vec basis_a(lag->N);
  cx_vec c1(lag->N);
  cx_vec c2(lag->N);
  cx_vec c(lag->N);
  int numpoles,n;
  state *st=new state(lag->r.size(),lag);
  if(potential->type=="nloc" || potential->type=="locnloc") numpoles=potential->poles.n_elem;
  for(j=0;j<lag->N;j++)
    {
      // vector of length N with the value of each Lagrange regular function at a:
      basis_a(j)=pow(-1.,lag->N+j+1)/sqrt(lag->a*lag->x[j]*(1-lag->x[j]));
    }

  // Kinetic energy, Bloch term and energy eigenvalue (regular basis)
  for(i=0;i<lag->N;i++)
    {
      TLmatrix(i,i)=hbarx*((4.*lag->N*lag->N+4.*lag->N+3.0)*lag->x[i]*(1.-lag->x[i])-6.*lag->x[i]+1.)/
        (3.*lag->a*lag->a*(lag->x[i]*lag->x[i])*((1.-lag->x[i])*(1.-lag->x[i])));
      for(j=i+1;j<lag->N;j++)
        {
          part3=pow(-1.,i+j)/(lag->a*lag->a*sqrt(lag->x[i]*lag->x[j]*(1.-lag->x[i])*(1.-lag->x[j])));
          part4=(lag->N*lag->N*1.+lag->N*1.0+1.0+(lag->x[i]+lag->x[j]-2.*lag->x[i]*lag->x[j])/
                 ((lag->x[i]-lag->x[j])*(lag->x[i]-lag->x[j]))-1./(1.-lag->x[i])-1./(1.-lag->x[j]));
          TLmatrix(i,j)=hbarx*part3*part4;
          TLmatrix(j,i)=TLmatrix(i,j);
        }
    }
  // Potential matrix (multiplied by rj*rj), including centrifugal barrier
  for(i=0;i<lag->N;i++)
    {
      ri=lag->a*lag->x[i];
      // central potential+centrifugal barrier
      Vmatrix(i,i)=potential->pot_reduced(i)+hbarx*l*(l+1.)/(ri*ri);
      if(potential->type=="nloc" || potential->type=="locnloc")
        {
          for(j=0;j<lag->N;j++)
            {
              rj=lag->a*lag->x[j];
              potential->nlpot_reduced(i,j)=0.;
              for(n=0;n<numpoles;n++)
                {
                  potential->nlpot_reduced(i,j)-=1./(energy-potential->poles(n))*
                    conj(potential->overlaps[n].wf_reduced(i))*potential->overlaps[n].wf_reduced(j);
                }
              Vmatrix(i,j)+=lag->a*sqrt(lag->w[i]*lag->w[j]/4.)*potential->nlpot_reduced(i,j);
            }
        }
    }
  double delta_e,e1,e2,en1,en2,e_box2,
    q1,q2;
  for(delta_e=0.5;delta_e<0.5001;delta_e+=0.01)
    {
      //delta_e=1.;
      e1=energy-eres-delta_e;
      e2=energy-eres+delta_e;
      e_box2=e_box-e2;
      //e1=e_box;
      cout<<"intervals: 0->"<<e1<<" and "<<e2<<"->"<<e_box<<endl;
      cout<<"of length "<<e1<<" and "<<e_box2<<endl;
      for(e_lagpoints=40;e_lagpoints<41;e_lagpoints++)
        {
          lagrange lag_e(e_points,e_lagpoints,e_box);
          //lag_e.N=e_lagpoints;
          lag_e.LagrangeBasis();
          g.zeros();
          g1.zeros();
          g2.zeros();
          for(n=0;n<e_lagpoints;n++)
            {
              en=e_box*lag_e.x[n];
              //              en=energy;
              en1=e1*lag_e.x[n];
              en2=e2+e_box2*lag_e.x[n];
              q=sqrt(en1/hbarx);
              q1=sqrt(en1/hbarx);
              q2=sqrt(en2/hbarx);
              // Calculation from 0 to box_e
              Ematrix=eye<cx_mat>(lag->N,lag->N)*en;
              // Initialization of outgoing (Hp) and ingoing (Hm) Coulomb functions at a
              gsl_sf_coulomb_wave_FG_e(etac,q*lag->a,l,0,&F,&Fp,&G,&Gp,&exp_F,&exp_G);
              Hp=(G.val+I*F.val);
              Hm=(G.val-I*F.val);

              // Initialization of the derivatives of Coulomb functions at a
              Hpp=q*(Gp.val+I*Fp.val);
              Hmp=q*(Gp.val-I*Fp.val);

              //Green's function
              Gmatrix=inv(TLmatrix+Vmatrix-Ematrix);

              // R-matrix in the regular basis (eq. (3.12) DB)
              Rmatrix=hbarx*dot(basis_a.t(),Gmatrix*basis_a)/lag->a;

              //S-matrix for the regular function
              S=(Hm-lag->a*Rmatrix*Hmp)/(Hp-lag->a*Rmatrix*Hpp);

              // Phase shift for the regular function
              phase_shift=-I*log(S)/2.;

              //derivative of regular function at a
              up_a=(Hmp-S*Hpp);

              //regular function at a
              u_a=(Hm-S*Hp);

              // c coefficients for the regular function (see eq. (3.13) DB )
              c=hbarx*up_a*Gmatrix*basis_a;
              // Expand(st,lag,c);
              // Write(st->r,st->wf,&misc1);
              // c=normalise(c);
              // Expand(st,lag,c);
              // Write(st->r,st->wf,&misc2);
              // exit(0);

              // Calculation from 0 to E-Delta_E
              Ematrix=eye<cx_mat>(lag->N,lag->N)*en1;
              // Initialization of outgoing (Hp) and ingoing (Hm) Coulomb functions at a
              gsl_sf_coulomb_wave_FG_e(etac,q1*lag->a,l,0,&F,&Fp,&G,&Gp,&exp_F,&exp_G);
              Hp=(G.val+I*F.val);
              Hm=(G.val-I*F.val);

              // Initialization of the derivatives of Coulomb functions at a
              Hpp=q*(Gp.val+I*Fp.val);
              Hmp=q*(Gp.val-I*Fp.val);

              //Green's function
              Gmatrix=inv(TLmatrix+Vmatrix-Ematrix);

              // R-matrix in the regular basis (eq. (3.12) DB)
              Rmatrix=hbarx*dot(basis_a.t(),Gmatrix*basis_a)/lag->a;

              //S-matrix for the regular function
              S=(Hm-lag->a*Rmatrix*Hmp)/(Hp-lag->a*Rmatrix*Hpp);

              // Phase shift for the regular function
              phase_shift=-I*log(S)/2.;

              //derivative of regular function at a
              up_a=(Hmp-S*Hpp);

              //regular function at a
              u_a=(Hm-S*Hp);

              // c coefficients for the regular function (see eq. (3.13) DB )
              c1=hbarx*up_a*Gmatrix*basis_a;
              c1=normalise(c1);

              // Calculation from E+Delta_E to e_box
              Ematrix=eye<cx_mat>(lag->N,lag->N)*en2;
              // Initialization of outgoing (Hp) and ingoing (Hm) Coulomb functions at a
              gsl_sf_coulomb_wave_FG_e(etac,q2*lag->a,l,0,&F,&Fp,&G,&Gp,&exp_F,&exp_G);
              Hp=(G.val+I*F.val);
              Hm=(G.val-I*F.val);

              // Initialization of the derivatives of Coulomb functions at a
              Hpp=q*(Gp.val+I*Fp.val);
              Hmp=q*(Gp.val-I*Fp.val);

              //Green's function
              Gmatrix=inv(TLmatrix+Vmatrix-Ematrix);

              // R-matrix in the regular basis (eq. (3.12) DB)
              Rmatrix=hbarx*dot(basis_a.t(),Gmatrix*basis_a)/lag->a;

              //S-matrix for the regular function
              S=(Hm-lag->a*Rmatrix*Hmp)/(Hp-lag->a*Rmatrix*Hpp);

              // Phase shift for the regular function
              phase_shift=-I*log(S)/2.;

              //derivative of regular function at a
              up_a=(Hmp-S*Hpp);

              //regular function at a
              u_a=(Hm-S*Hp);

              // c coefficients for the regular function (see eq. (3.13) DB )
              c2=hbarx*up_a*Gmatrix*basis_a;
              c2=normalise(c2);

              //misc3<<en<<" "<<real(c(2))<<" "<<imag(c(2))<<endl;
              //g(2,2)+=en*lag_e.w[n]*e_box/2.;
              for(i=0;i<lag->N;i++)
                {
                  ri=lag->a*lag->x[i];
                  g(i,i)+=((2./(ri*ri)*lag->a*sqrt(lag->w[i]*lag->w[i]))*
                           conj(c(i))*c(i)/(energy-en-eres+I*gammares))*lag_e.w[n]*e_box/2.;
                  g1(i,i)+=((2./(ri*ri)*lag->a*sqrt(lag->w[i]*lag->w[i]))*
                            conj(c1(i))*c1(i)/(energy-en1-eres))*lag_e.w[n]*e1/2.;
                  g2(i,i)+=((2./(ri*ri)*lag->a*sqrt(lag->w[i]*lag->w[i]))*
                            conj(c2(i))*c2(i)/(energy-en2-eres))*lag_e.w[n]*e_box2/2.;
                  for(j=i+1;j<lag->N;j++)
                    {
                      rj=lag->a*lag->x[j];
                      g(i,j)+=((2./(ri*rj)*lag->a*sqrt(lag->w[i]*lag->w[j]))*
                               conj(c (i))*c (j)/(energy-en-eres+I*gammares))*lag_e.w[n]*e_box/2.;
                      g1(i,j)+=((2./(ri*rj)*lag->a*sqrt(lag->w[i]*lag->w[j]))*
                                conj(c1(i))*c1(j)/(energy-en1-eres))*lag_e.w[n]*e1/2.;
                      g2(i,j)+=((2./(ri*rj)*lag->a*sqrt(lag->w[i]*lag->w[j]))*
                                conj(c2(i))*c2(j)/(energy-en2-eres))*lag_e.w[n]*e_box2/2.;
                      g(j,i)=g(i,j);
                      g1(j,i)=g1(i,j);
                      g2(j,i)=g2(i,j);
                    }
                }
              // misc1<<en1<<"  "<<en2<<"  "<<imag(g(2,2))<<"  "<<real(g(2,2))
              //      <<"  "<<imag(g1(2,2))<<"  "<<real(g1(2,2))
              //      <<"  "<<imag(g2(2,2))<<"  "<<real(g2(2,2))<<"  "<<real(g1(2,2)+g2(2,2))<<endl;
            }
          //cout<<" value: "<<g(2,2)<<endl;
          //misc2<<lag_e.N<<"  "<<real(g1(2,2)+g2(2,2))<<"  "<<real(g(2,2))<<endl;
        }
      //misc3<<delta_e<<"  "<<-real(g(2,2))/0.0617563<<"  "<<imag(g(2,2))<<endl;
    }

  //  Calculation of imaginary part at the resonance
  q=sqrt((energy-eres)/hbarx);
  // Calculation from 0 to box_e
  Ematrix=eye<cx_mat>(lag->N,lag->N)*(energy-eres);
  // Initialization of outgoing (Hp) and ingoing (Hm) Coulomb functions at a
  gsl_sf_coulomb_wave_FG_e(etac,q*lag->a,l,0,&F,&Fp,&G,&Gp,&exp_F,&exp_G);
  Hp=(G.val+I*F.val);
  Hm=(G.val-I*F.val);

  // Initialization of the derivatives of Coulomb functions at a
  Hpp=q*(Gp.val+I*Fp.val);
  Hmp=q*(Gp.val-I*Fp.val);

  //Green's function
  Gmatrix=inv(TLmatrix+Vmatrix-Ematrix);

  // R-matrix in the regular basis (eq. (3.12) DB)
  Rmatrix=hbarx*dot(basis_a.t(),Gmatrix*basis_a)/lag->a;

  //S-matrix for the regular function
  S=(Hm-lag->a*Rmatrix*Hmp)/(Hp-lag->a*Rmatrix*Hpp);

  // Phase shift for the regular function
  phase_shift=-I*log(S)/2.;

  //derivative of regular function at a
  up_a=(Hmp-S*Hpp);

  //regular function at a
  u_a=(Hm-S*Hp);

  // c coefficients for the regular function (see eq. (3.13) DB )
  c=hbarx*up_a*Gmatrix*basis_a;
  c=normalise(c);
  for(i=0;i<lag->N;i++)
    {
      ri=lag->a*lag->x[i];
      g1(i,i)+=((-2.*I*PI/(ri*ri)*lag->a*sqrt(lag->w[i]*lag->w[i]))*
                conj(c(i))*c(i));
      for(j=i+1;j<lag->N;j++)
        {
          rj=lag->a*lag->x[j];
          g1(i,j)+=((-2.*I*PI/(ri*rj)*lag->a*sqrt(lag->w[i]*lag->w[j]))*
                    conj(c(i))*c(j));
          g1(j,i)=g1(i,j);
        }
    }
}
/**
 // l-dependent Green's function calculated
 // in the Lehmann representation.
 */
void LittleGl(double mass,double q1q2, nlpotential *potential,lagrange *lag,cx_mat &g,
              double energy,int l)
{
  double hbarx,central,part1,part2,part3,part4,ri,rj,q,etac,
    exp_F,exp_G,delta_a,bloch,nr,ni,eres,gammares;
  complejo pot,Rmatrix,Hp,Hm,Hmp,Hpp,S,phase_shift,factor,vloc
    ,up_a,u_a,sum,sum1,sum2,sum3;
  double delta_e,e1,e2,en1,en2,e_box2,
    q1,q2;
  int e_points,e_lagpoints;
  double e_box,en;
  //cout<<"energy: "<<energy<<endl;
  e_points=10;
  e_lagpoints=20;
  e_box=30;
  int i,j;
  gsl_sf_result F,G,Fp,Gp;
  lagrange lag_e(e_points,e_lagpoints,e_box);
  lag_e.LagrangeBasis();
  if(energy==0.) energy=0.000001;
  hbarx=HC*HC/(2.*AMU*mass);
  q=sqrt(energy/hbarx); // momentum
  etac=q1q2*mass*E2HC*AMU/(HC*q); // Sommerfeld parameter
  cx_mat TLmatrix=zeros<cx_mat>(lag->N,lag->N); //Kinetic energy matrix (regular)
  cx_mat Vmatrix=zeros<cx_mat>(lag->N,lag->N); //Potential  matrix
  cx_mat Gmatrix=zeros<cx_mat>(lag->N,lag->N); //Green's funcion (regular)
  cx_mat Ematrix=eye<cx_mat>(lag->N,lag->N)*energy;
  cx_mat g1=zeros<cx_mat>(lag->N,lag->N)*energy;
  cx_mat g2=zeros<cx_mat>(lag->N,lag->N)*energy;
  vec basis_a(lag->N);
  cx_vec c1(lag->N);
  cx_vec c2(lag->N);
  int numpoles,n;
  if(potential->type=="nloc" || potential->type=="locnloc") numpoles=potential->poles.n_elem;
  for(j=0;j<lag->N;j++)
    {
      // vector of length N with the value of each Lagrange regular function at a:
      basis_a(j)=pow(-1.,lag->N+j+1)/sqrt(lag->a*lag->x[j]*(1-lag->x[j]));
    }

  // Kinetic energy, Bloch term and energy eigenvalue (regular basis)
  for(i=0;i<lag->N;i++)
    {
      TLmatrix(i,i)=hbarx*((4.*lag->N*lag->N+4.*lag->N+3.0)*lag->x[i]*(1.-lag->x[i])-6.*lag->x[i]+1.)/
        (3.*lag->a*lag->a*(lag->x[i]*lag->x[i])*((1.-lag->x[i])*(1.-lag->x[i])));
      for(j=i+1;j<lag->N;j++)
        {
          part3=pow(-1.,i+j)/(lag->a*lag->a*sqrt(lag->x[i]*lag->x[j]*(1.-lag->x[i])*(1.-lag->x[j])));
          part4=(lag->N*lag->N*1.+lag->N*1.0+1.0+(lag->x[i]+lag->x[j]-2.*lag->x[i]*lag->x[j])/
                 ((lag->x[i]-lag->x[j])*(lag->x[i]-lag->x[j]))-1./(1.-lag->x[i])-1./(1.-lag->x[j]));
          TLmatrix(i,j)=hbarx*part3*part4;
          TLmatrix(j,i)=TLmatrix(i,j);
        }
    }
  // Potential matrix (multiplied by rj*rj), including centrifugal barrier
  for(i=0;i<lag->N;i++)
    {
      ri=lag->a*lag->x[i];
      // central potential+centrifugal barrier
      Vmatrix(i,i)=potential->pot_reduced(i)+hbarx*l*(l+1.)/(ri*ri);
      if(potential->type=="nloc" || potential->type=="locnloc")
        {
          for(j=0;j<lag->N;j++)
            {
              rj=lag->a*lag->x[j];
              potential->nlpot_reduced(i,j)=0.;
              for(n=0;n<numpoles;n++)
                {
                  potential->nlpot_reduced(i,j)-=1./(energy-potential->poles(n))*
                    conj(potential->overlaps[n].wf_reduced(i))*potential->overlaps[n].wf_reduced(j);
                }
              Vmatrix(i,j)+=lag->a*sqrt(lag->w[i]*lag->w[j]/4.)*potential->nlpot_reduced(i,j);
            }
        }
    }
  delta_e=0.04;
  e1=energy-delta_e;
  e2=energy+delta_e;
  e_box2=e_box-e2;
  for(n=0;n<e_lagpoints;n++)
    {
      en1=e1*lag_e.x[n];
      en2=e2+e_box2*lag_e.x[n];
      if(en1<=0 || en2<=0)
        {
          cout<<"Warning! "<<endl;
          cout<<e1<<"  "<<e2<<endl;
          return;
        }
      q1=sqrt(en1/hbarx);
      q2=sqrt(en2/hbarx);

      // Calculation from 0 to E-Delta_E
      Ematrix=eye<cx_mat>(lag->N,lag->N)*en1;
      gsl_sf_coulomb_wave_FG_e(etac,q1*lag->a,l,0,&F,&Fp,&G,&Gp,&exp_F,&exp_G);
      Hp=(G.val+I*F.val);
      Hm=(G.val-I*F.val);
      Hpp=q*(Gp.val+I*Fp.val);
      Hmp=q*(Gp.val-I*Fp.val);
      Gmatrix=inv(TLmatrix+Vmatrix-Ematrix);
      Rmatrix=hbarx*dot(basis_a.t(),Gmatrix*basis_a)/lag->a;
      S=(Hm-lag->a*Rmatrix*Hmp)/(Hp-lag->a*Rmatrix*Hpp);
      phase_shift=-I*log(S)/2.;
      up_a=(Hmp-S*Hpp);
      u_a=(Hm-S*Hp);
      c1=hbarx*up_a*Gmatrix*basis_a;
      //c1=normalise(c1);
      // for(i=0;i<lag->N;i++)
      //   {
      //     misc1<<lag->a*lag->x[i]<<"  "<<abs(c1(i))<<endl;
      //   }
      // Calculation from E+Delta_E to e_box
      Ematrix=eye<cx_mat>(lag->N,lag->N)*en2;
      gsl_sf_coulomb_wave_FG_e(etac,q2*lag->a,l,0,&F,&Fp,&G,&Gp,&exp_F,&exp_G);
      Hp=(G.val+I*F.val);
      Hm=(G.val-I*F.val);
      Hpp=q*(Gp.val+I*Fp.val);
      Hmp=q*(Gp.val-I*Fp.val);
      Gmatrix=inv(TLmatrix+Vmatrix-Ematrix);
      Rmatrix=hbarx*dot(basis_a.t(),Gmatrix*basis_a)/lag->a;
      S=(Hm-lag->a*Rmatrix*Hmp)/(Hp-lag->a*Rmatrix*Hpp);
      phase_shift=-I*log(S)/2.;
      up_a=(Hmp-S*Hpp);
      u_a=(Hm-S*Hp);
      c2=hbarx*up_a*Gmatrix*basis_a;
      //c2=normalise(c2);
      // for(i=0;i<lag->N;i++)
      //   {
      //     misc2<<lag->a*lag->x[i]<<"  "<<abs(c2(i))<<endl;
      //   }
      // exit(0);
      for(i=0;i<lag->N;i++)
        {
          ri=lag->a*lag->x[i];
          g1(i,i)+=((2./(ri*ri)*lag->a*sqrt(lag->w[i]*lag->w[i]))*
                    conj(c1(i))*c1(i)/(energy-en1))*lag_e.w[n]*e1/2.;
          g2(i,i)+=((2./(ri*ri)*lag->a*sqrt(lag->w[i]*lag->w[i]))*
                    conj(c2(i))*c2(i)/(energy-en2))*lag_e.w[n]*e_box2/2.;
          for(j=i+1;j<lag->N;j++)
            {
              rj=lag->a*lag->x[j];
              g1(i,j)+=((2./(ri*rj)*lag->a*sqrt(lag->w[i]*lag->w[j]))*
                        conj(c1(i))*c1(j)/(energy-en1))*lag_e.w[n]*e1/2.;
              g2(i,j)+=((2./(ri*rj)*lag->a*sqrt(lag->w[i]*lag->w[j]))*
                        conj(c2(i))*c2(j)/(energy-en2))*lag_e.w[n]*e_box2/2.;
              g1(j,i)=g1(i,j);
              g2(j,i)=g2(i,j);
            }
        }
    }
  //  Calculation of imaginary part at the resonance
  if(energy>=0)
    {
      q=sqrt((energy)/hbarx);
      Ematrix=eye<cx_mat>(lag->N,lag->N)*(energy);
      gsl_sf_coulomb_wave_FG_e(etac,q*lag->a,l,0,&F,&Fp,&G,&Gp,&exp_F,&exp_G);
      Hp=(G.val+I*F.val);
      Hm=(G.val-I*F.val);
      Hpp=q*(Gp.val+I*Fp.val);
      Hmp=q*(Gp.val-I*Fp.val);
      Gmatrix=inv(TLmatrix+Vmatrix-Ematrix);
      Rmatrix=hbarx*dot(basis_a.t(),Gmatrix*basis_a)/lag->a;
      S=(Hm-lag->a*Rmatrix*Hmp)/(Hp-lag->a*Rmatrix*Hpp);
      phase_shift=-I*log(S)/2.;
      up_a=(Hmp-S*Hpp);
      u_a=(Hm-S*Hp);
      c1=hbarx*up_a*Gmatrix*basis_a;
      c1=normalise(c1);
      for(i=0;i<lag->N;i++)
        {
          ri=lag->a*lag->x[i];
          g1(i,i)+=((-2.*I*PI/(ri*ri)*lag->a*sqrt(lag->w[i]*lag->w[i]))*
                    conj(c1(i))*c1(i));
          for(j=i+1;j<lag->N;j++)
            {
              rj=lag->a*lag->x[j];
              g1(i,j)+=((-2.*I*PI/(ri*rj)*lag->a*sqrt(lag->w[i]*lag->w[j]))*
                        conj(c1(i))*c1(j));
              g1(j,i)=g1(i,j);
            }
        }
    }
  g+=g1+g2;
  //misc1<<energy<<" "<<real(g(2,2))<<" "<<imag(g(2,2))<<endl;
  //exit(0);
}

/**
   Generates a bound state by adjusting the depth of the potential in order to set the binding energy.
   The returned value is the adjustment constant
*/
double state::StateAdjust(double mass,double q1q2, nlpotential *potential, lagrange *lag, double tolerance)
{
  double scalebig=1.e3;
  double scalesmall=1.e-3;
  double scale=scalebig;
  short int flag;
  flag=GenBound(mass,q1q2,potential,lag,scale,tolerance);
  while (flag != 0)
    {
      scale=(scalebig+scalesmall)/2.;
      flag=GenBound(mass,q1q2,potential,lag,scale,tolerance);
      if (flag==-1) scalebig=scale;
      if (flag==1) scalesmall=scale;
    }
  cout<<"Potential scaling factor: "<<scale<<" Potential depth: "<<scale*real(potential->pot[0])<<"\n";
  return scale;
}







/**
    Coulomb phase shift
*/
double deltac(int l,double etac)
{
  int neuler=5000;
  int n,i;
  double euler=0.5772156649;
  double constante=0.;
  double tr=PI/180.;
  double dif,dumb;
  double* delc=new double [neuler+1];
  for(n=1; n<l+1; n++)
    {
      constante+=1./double(n);
    }
  delc[0]=etac/(1.+double(l))-atan(etac/(1.+double(l)));
  for(n=1; n<neuler; n++)
    {
      delc[n]=delc[n-1]+etac/(1.+double(l)+double(n))
        -atan(etac/(1.+double(l)+double(n)));
      dif=delc[n]-delc[n-1];
      if (abs(dif)<1.e-4) break;
    }
  dumb=delc[n]+etac*(constante-euler);
  delete[] delc;
  return dumb;
}
/**
    Coulomb scattering amplitude, in units of inverse k
*/
void  fcoul(vec& theta,cx_vec& fc,double etac,int pts,double k)
{
  int l,i;
  double euler=0.5772156649;
  double fase,argam,sqrut,fact,dife,th;
  double* delc=new double [NEULER+1];
  double* dif=new double [NEULER+1];
  delc[1]=atan(etac);
  for(l=2; l<NEULER; l++)
    {
      delc[l]=delc[l-1]+atan(etac/double(l));
      fase=etac*log(double(l)+0.5);
      dif[l]=delc[l]-fase;
      dife=dif[l]-dif[l-1];
      if(abs(dife)<1.0e-04) break;
    }
  argam=-dif[l];
  for(i=0; i<pts; i++)
    {
      th=theta[i]/2.;
      fact=-2.*etac*log(sin(th))+2.*argam;
      sqrut=etac/(2.*k*sin(th)*sin(th));
      fc[i]=-exp(I*fact)*sqrut;
    }
  delete[] delc;
  delete[] dif;
}

double inline interpolate(double x1,double x2,double fx1,double fx2,double x)
{
  return fx1+((fx2-fx1)/(x2-x1))*(x-x1);
}


complejo inline interpolate(double x1,double x2,complejo fx1,complejo fx2,double x)
{
  return fx1+((fx2-fx1)/(x2-x1))*(x-x1);
}
complejo NumerovGreen(double mass,double q1q2, nlpotential *potential,lagrange *lag,
                      lagrange *lag_i,cx_vec &c,cx_vec &c_i,state *st,state *st_i)
{
  int i, i_1, i_2;
  double hbarx, dd, radio_1, radio_2, x, y, ex1, ex2, etac, q,delta_r,spinorbit,radio_match;
  complejo delta,derivada_log,fu1,fu2,factor_regular;
  gsl_complex deltagsl;
  gsl_sf_result F1,G1,F2,G2,Fp,Gp;
  complejo *pot=new complejo[st->r.size()];
  if (st->energy < 0.) Error( "Negative energy in GeneraGreenFunction");
  delta_r=lag->r[3]-lag->r[2];
  for (i=0;i<st_i->r.size();i++) {
    st->r(i)=delta_r*(i+1.);
    st_i->r(i)=delta_r*(i+1.);
  }
  radio_match=20.;
  hbarx=HC*HC/(2.*AMU*mass);
  dd=delta_r*delta_r/hbarx;
  q=sqrt(st->energy/hbarx);
  etac=q1q2*mass*E2HC*AMU/(HC*q);
  for (i=0;i<st->r.size();i++) {
    pot[i]=potential->pot(i)+(st->l*(st->l+1.))*hbarx /(st->r(i)*st->r(i));
  }
  st->wf(0)=1.e-10;
  st->wf(1)=(2.*(1.-0.416666667*dd*(-pot[0]+st->energy))*st->wf(0))
    /(1.+0.083333333*dd*(-pot[1]+st->energy));
  st_i->wf(0)=0.;
  st_i->wf(1)=0.;
  for (i=1;i<st->r.size()-1;i++) {
    st_i->wf(i+1)=0.;
    st->wf(i+1)=(2.*(1.-0.416666667*dd*(-pot[i]+st->energy))
                 *st->wf(i)-(1.+0.083333333*dd*(-pot[i-1]+st->energy))*st->wf(i-1))
      /(1.+0.083333333*dd*(-pot[i+1]+st->energy));
  }
  radio_1=radio_match;
  //  i_1=int(ceil(radio_1/delta_r))-1;
  i_1=int(ceil(radio_1/delta_r))-3;
  radio_1=delta_r*(i_1 + 1.);
  fu1=st->wf(i_1);
  radio_2=radio_1+2.*delta_r;
  i_2=int(ceil(radio_2/delta_r))-1;
  radio_2=delta_r*(i_2+1.);
  fu2=st->wf(i_2);
  derivada_log=fu1/fu2;
  gsl_sf_coulomb_wave_FG_e(etac,q*radio_1,st->l,0,&F1,&Fp,&G1,&Gp,&ex1,&ex2);
  gsl_sf_coulomb_wave_FG_e(etac,q*radio_2,st->l,0,&F2,&Fp,&G2,&Gp,&ex1,&ex2);
  x=real((F1.val-F2.val*derivada_log)/(-G1.val+G2.val*derivada_log));
  y=imag((F1.val-F2.val*derivada_log)/(-G1.val+G2.val*derivada_log));
  GSL_SET_COMPLEX(&deltagsl,x,y);
  delta=(gsl_complex_arctan(deltagsl).dat[0]+I*gsl_complex_arctan(deltagsl).dat[1]); // phase shift
  cout<<"phase shift: "<<delta<<endl;
  gsl_sf_coulomb_wave_FG_e(etac,q*st->r(st->r.size()-1),st->l,0,&F1,&Fp,&G1,&Gp,&ex1,&ex2);
  gsl_sf_coulomb_wave_FG_e(etac,q*st->r(st->r.size()-2),st->l,0,&F2,&Fp,&G2,&Gp,&ex1,&ex2);
  //st_i->wf(st->r.size()-1)=I*F1.val+G1.val;
  //st_i->wf(st->r.size()-2)=I*F2.val+G2.val;
  st_i->wf(st->r.size()-1)=exp(I*(delta))*(cos(delta)*G1.val-sin(delta)*F1.val);
  st_i->wf(st->r.size()-2)=exp(I*(delta))*(cos(delta)*G2.val-sin(delta)*F2.val);

  for (i=st->r.size()-2;i>0;i--) {
    st_i->wf(i-1)= (2.*(1.-0.416666667*dd*(-pot[i]+st_i->energy))
                    *st_i->wf(i)-(1.+0.083333333*dd*(-pot[i+1]+st_i->energy))
                    *st_i->wf(i+1))/(1.+0.083333333*dd*(-pot[i-1]+st_i->energy));
  }
  gsl_sf_coulomb_wave_FG_e(etac,q*radio_1,st_i->l,0,&F1,&Fp,&G1,&Gp,&ex1,&ex2);
  factor_regular=exp(I*(delta))*(cos(delta)*F1.val+sin(delta)*G1.val)/fu1;
  // cout << "factor_regular:" << factor_regular << endl;
  for (i=0;i<st_i->r.size();i++) {
    st->wf(i)= factor_regular*st->wf(i);
    // misc5<<st->r[i]<<"  "<<real(st->wf[i])<<"  "<<imag(st->wf[i])<<"  "<<abs(st->wf[i])<<endl;
  }
    fu1=Wronskian(st,st_i);
    cout<<"Wronskian numerov: "<<fu1<<"  "<<abs(fu1)<<"  "<<q<<endl;
    exit(0);
  // cout << "st->wf(10):"<< st->wf(10) << endl;
  //gsl_sf_coulomb_wave_FG_e(etac,q*radio_1,st_i->l,0,&F1,&Fp,&G1,&Gp,&ex1,&ex2);
  //fu1=st_i->wf(i_1);
  //factor_regular=exp(I*(delta))*(sin(delta)*F1.val-cos(delta)*G1.val)/fu1;
  // for (i=0;i<st_i->r.size();i++) {
  //   gsl_sf_coulomb_wave_FG_e(etac,q*st_i->r(i),st_i->l,0,&F1,&Fp,&G1,&Gp,&ex1,&ex2);
  //   //st_i->wf(i)= factor_regular*st_i->wf(i);
  //   //misc1<<st_i->r(i)<<"  "<<abs(st->wf(i))<<"  "<<abs(st_i->wf(i))<<"  "<<F1.val<<"  "<<G1.val<<"  "<<
  //   //abs(exp(I*(delta))*(cos(delta)*F1.val+sin(delta)*G1.val))<<"  "<<
  //   //abs(exp(I*(delta))*(sin(delta)*F1.val-cos(delta)*G1.val))<<"  "<<abs(st->wf(i)*st_i->wf(i))<<endl;
  // }
  return delta;
}

/**
   Computes the  deformed potential V(r,\theta) according to the parametrization
   r=r0(1+\sum \beta_\lambda Y_\lambda). The vector beta is (beta_1,beta_2,beta_3,beta_4 ...)
   The result is stored in the 2-dimensional matrix def_pot(r,theta). *lag is the Lagrange object associated
   with the \theta variable.
*/
void optical::Deform(vec beta,cx_mat def_pot,cx_mat def_pot_red,lagrange *lag)
{
  double theta,costheta,deltaR;
  int n,m,k;
  vec radius=vec(lag->N);
  vec radiusW=vec(lag->N);
  vec radiusWd=vec(lag->N);
  // r(\theta)=r0(1+\sum \beta_\lambda Y_\lambda(\theta))
  for(m=0;m<lag->N;m++)
    {
      radius(m)=radV;
      radiusW(m)=radW;
      radiusWd(m)=radWd;
      theta=lag->x[m]*PI;
      costheta=cos(theta);
      for(k=0;k<beta.size();k++)
        {
          deltaR=beta(k)*gsl_sf_legendre_sphPlm(k,0,costheta);
          radius(m)+=radV*deltaR;
          radiusW(m)+=radW*deltaR;
          radiusWd(m)+=radWd*deltaR;
        }
    }

  // Deformed potential
  for(n=0;n<r.size();n++)
    {
      for(m=0;m<lag->N;m++)
        {
          def_pot(n,m)=-V/(1.+exp((r(n)-radius(m))/aV))-I*W/
            (1.+exp((r(n)-radiusW(m))/aW))-4.*I*Wd*
            exp((r(n)-radiusWd(m))/aWd)/((1.+exp((r(n)-radiusWd(m))/aWd))
                                         *(1.+exp((r(n)-radiusWd(m))/aWd)))
            -Wr*exp((r(n)-radius(m))/aV)/((1.+exp((r(n)-radius(m))/aV))
                                          *(1.+exp((r(n)-radius(m))/aV)));
        }
    }

  // Deformed reduced potential
  for(n=0;n<r_reduced.size();n++)
    {
      for(m=0;m<lag->N;m++)
        {
          def_pot_red(n,m)=-V/(1.+exp((r_reduced(n)-radius(m))/aV))-I*W/
            (1.+exp((r_reduced(n)-radiusW(m))/aW))-4.*I*Wd*
            exp((r_reduced(n)-radiusWd(m))/aWd)/((1.+exp((r_reduced(n)-radiusWd(m))/aWd))
                                                 *(1.+exp((r_reduced(n)-radiusWd(m))/aWd)))
            -Wr*exp((r_reduced(n)-radius(m))/aV)/((1.+exp((r_reduced(n)-radius(m))/aV))
                                                  *(1.+exp((r_reduced(n)-radius(m))/aV)));

        }
    }
}

/**
   Expand the function function(r,\theta) in multipoles \lambda, with \lambda=1 to num_multipoles. The result
   is stored in the matrix m_function(\lambda,r)
*/
void MultipoleDecomposition(cx_mat function,cx_mat m_function,int num_multipoles,lagrange *lag)
{
  int nr,ntheta,k;
  double costheta,theta,sintheta,spherical_h;
  for(ntheta=0;ntheta<lag->N;ntheta++)
    {
      theta=lag->x[ntheta]*PI;
      costheta=cos(theta);
      sintheta=sin(theta);
      for(k=0;k<=num_multipoles;k++)
        {
          // spherical_h=gsl_sf_legendre_Pl(k,costheta);
          spherical_h = gsl_sf_legendre_sphPlm(k,0,costheta);
          for(nr=0;nr<function.n_rows;nr++)
            {
              m_function(k,nr)+=function(nr,ntheta)*spherical_h*sintheta*lag->w[ntheta]*PI/2.;
            }
        }
    }
}

/**
   Generates a single particle wavefunction solving a Schrodinger equation for the potential pot,
   and stores it in the state st. The depth of the potential
   is adjusted in order to reproduce the binding energy of the state st. If the potential pot is complex,
   only the real part is used. If it is non local, only the local component is used. The final wavefunction
   is normalized so that phi~fm^{-3/2}.
*/
void GenerateSPWF(nlpotential* pot,state* st,parameters* parm,double mass,lagrange *lag)
{
  double energy,etrial,vmax,vmin,scale,delta_r,dd,q,
    centr,Wlim,hbarx,espw,Emin,Emax,vv,sx,norm,v0;
  int i,ND,count,index;
  energy=st->energy;
  etrial=MAX_ENERGY;
  vmax=MAX_ENERGY+10.;
  vmin=-MAX_ENERGY;
  delta_r=pot->r(2)-pot->r(1);
  hbarx=HC*HC/(2.*AMU*mass);
  dd=delta_r*delta_r/hbarx;
  Wlim=1.e-13;
  centr=(st->l*(st->l+1.))*hbarx;
  count=0;
  while(fabs(etrial-energy)>EPSILON)
    {
      v0=abs(0.5*(vmax+vmin));
      scale=abs(0.5*(vmax+vmin)/real(pot->pot(0)));
      Emin=MIN_ENERGY;
      Emax=MAX_ENERGY;
      pot->pot=scale*pot->pot;
      pot->pot_reduced=scale*pot->pot_reduced;
      while (fabs(-Emin+Emax)>Wlim) {
        espw=(Emin+ Emax)/2.0;
        st->wf(0)=pow(delta_r,(st->l+1));
        st->wf(1)=pow(2.0*delta_r,(st->l+1));
        ND=0;
        for (i=1;i<pot->r.size()-1;i++) {
          vv=real(pot->pot(i))+(centr)/(pot->r(i)*pot->r(i));
          sx=dd*(vv-espw);
          st->wf(i+1)=(2.0+sx)*st->wf(i)-st->wf(i-1);
         // if (real(st->wf(i+1)*st->wf(i))<0.) {
         //   ND=ND+1;
         // }
          if (real(st->wf(i+1)*st->wf(i))<0. && (energy<0.)) ND=ND+1;
        }
        if (ND>st->nodes) Emax=espw;
        if (ND<=st->nodes) Emin=espw;
      }
      count++;
      st->energy=espw;
      etrial=st->energy;
      if(etrial>energy) vmin=v0;
      if(etrial<=energy) vmax=v0;
    }
  norm=0.;
  for (i=0;i<pot->r.size();i++) {
    st->r(i)=pot->r(i);
    norm+=abs(st->wf(i)*st->wf(i))*delta_r;
    st->wf(i)=st->wf(i)/st->r(i);
  }
  st->wf=st->wf*(1./sqrt(norm));
  for (i=0;i<lag->N;i++) {
    index=int(lag->xr[i]/delta_r)-1;
    if(index<0) index=0;
    if(index>=st->r.size()) index=st->r.size()-1;
    st->r_reduced(i)=lag->xr[i];
    st->wf_reduced(i)=st->wf(index);
  }
}


complejo Wronskian(state *st,state *st_i)
{
  int index;
  complejo delta,prime,prime_i;
  index=int(st->r.size()/2.);
  delta=st->r(index)-st->r(index-1);
  prime=(st->wf(index)-st->wf(index-1))/delta;
  prime_i=(st_i->wf(index)-st_i->wf(index-1))/delta;
  return st->wf(index)*prime_i-st_i->wf(index)*prime;
}

void Wronskian(state *st,state *st_i,nlpotential *U,lagrange *lag,double mass,double k,cx_vec &W)
{
  int i,j,dim,n;
  cx_vec sum(lag->N);
  double m_over_hbar;
  complejo sumtot=0,fp,gp,delta,wron;
  m_over_hbar=2.*mass*AMU/(HC*HC);
  dim=lag->N;
  sum.zeros();
  for(i=0;i<dim;i++)
    {
      //      cout<<st->wf_reduced(i)<<endl;
      for(j=0;j<dim;j++)
        {
          sum(i)+=m_over_hbar*U->nlpot_reduced(i,j)*(st->wf_reduced(i)*st_i->wf_reduced(j)-
                 st->wf_reduced(j)*st_i->wf_reduced(i))*lag->w[j]*lag->a/2.;
        }
//	cout << "sum(i) "<< sum(i) << endl;
    }
  delta=st->r(10)-st->r(9);
  for(i=0;i<st->r.size()-1;i++)
    {
      fp=(st->wf(i+1)-st->wf(i))/delta;
      gp=(st_i->wf(i+1)-st_i->wf(i))/delta;
      wron=st_i->wf(i)*fp-gp*st->wf(i);
      // misc2<<st->r(i)<<"  "<<real(wron)<<"  "<<imag(wron)<<"  "<<abs(wron)<<"  "
      //      <<real(fp)<<"  "<<imag(fp)<<"  "<<real(gp)<<"  "<<imag(gp)<<"  "
      //      <<real(st->wf(i))<<"  "<<imag(st->wf(i))<<"  "<<real(st_i->wf(i))<<"  "<<imag(st_i->wf(i))<<"  "<<endl;
    }

  for(i=0;i<dim;i++)
    {
      sumtot+=sum(i)*lag->w[i]*lag->a/2.;
      W(i)=k+sumtot;
      //misc1<<st->r_reduced[i]<<"  "<<real(W(i))<<"  "<<imag(W(i))<<"  "<<abs(W(i))<<endl;
    }
}




void CompoundElasticTmatrix(nlpotential* v,nlpotential* v0,vector <state>& overlaps, cx_mat coupling,vector <complejo>& tmatrix,
                            double inelastic_threshold,int lmax,double energy,lagrange* lag,double q1q2,double mass)
{
  state sti;
  cx_vec ps,c,ci;
  complejo psi;
  vector <state> st0;
  int level,l;
  for(l=0;l<lmax;l++)
    {
      tmatrix[l]=0.;
      st0[l].energy=energy;
      st0[l].l=l;
      ps(l)=st0[l].GenScatt(mass,q1q2,v,lag,c);
    }
  for(level=0;level<overlaps.size();level++)
    {
      if (overlaps[level].energy<=inelastic_threshold)
        {
          sti.energy=energy-overlaps[level].energy;
          sti.l=overlaps[level].l;
          psi=sti.GenScatt(mass,q1q2,v0,lag,ci);
          tmatrix[sti.l]+=TmatrixIntegral(&st0[l],&sti,coupling,lag,level);
        }
    }
}
complejo TmatrixIntegral(state *st1,state *st2,cx_mat coupling,lagrange *lag,int level)
{
  int n;
  complejo tm=0.;
  for(n=0;n<st1->wf_reduced.size();n++)
    {
      tm+=st1->wf_reduced(n)*st2->wf_reduced(n)*coupling(n,level)*lag->w[n]*lag->a/2.;
    }
  return tm;
}
void CompoundElastic(double k,vec& smatrix,vec& cx,vec& theta,
                     double mass,double q1q2)
{
  int l,n;
  double poly,costheta,c,deltath;
  deltath=PI/cx.size();
  for (n=0;n<cx.size();n++)
    {
      theta(n)=(n+1)*deltath;
    } 
  c=2.*mass*AMU/(k*k*k*HC*HC);
  for (n=0;n<cx.size();n++)
    {
      costheta=cos(theta(n));
      theta(n)=theta(n)*180./PI;
      for (l=0;l<smatrix.size();l++)
        {
          poly=gsl_sf_legendre_Pl(l,costheta);
          poly=poly*poly;
          cx(n)+=c*poly*smatrix(l)*(2.*l+1);
        }
    }
}
complejo VolIntegral(nlpotential *V, lagrange *lag)
{
  int i,j,dim;
  complejo sum_loc=0.,sum_nloc=0.;
  double m_over_hbar;
  dim=lag->N;
  for(i=0;i<dim;i++)
    {
      sum_loc+=V->pot_reduced(i)*V->r_reduced[i]*V->r_reduced[i]*lag->a*lag->w[i]/2.;
      for(j=0;j<dim;j++)
        {
          sum_nloc+=V->nlpot_reduced(i,j)*V->r_reduced[i]*V->r_reduced[j]*lag->a*lag->a*lag->w[i]*lag->w[j]/4.;
        }
    }
  return sum_loc+sum_nloc;
}
double SpectralFunction(state *st,state *st_i,cx_vec W,lagrange *lag)
{
  int i,dim;
  double sum=0.;
  complejo green;
  dim=lag->N;
  for(i=0;i<dim;i++)
    {
      green=st->wf_reduced(i)*st_i->wf_reduced(i);
      sum+=imag(green)*lag->a*lag->w[i]/2.;
    }
  return sum;
}

/*
Calculates the spectral function in MeV^{-1} given the Green's function in the Lagrange mesh,
in MeV^{-1}. 
*/
double SpectralFunction(cx_mat Gmatrix,lagrange *lag)
{
  int i,dim;
  double sum=0.;
  dim=lag->N;
  for(i=0;i<dim;i++)
    {
      sum+=imag(Gmatrix(i,i))/(2.*PI);
    }
  // return imag(trace(Gmatrix));
  return sum;
}
void LevelDensity(vector <state>& overlaps,ofstream *file)
{
  int n,num_states,cumulative,bin,cumulative_bin;
  double estep,max_energy,last_e;
  vector <double> l_density;
  vector <double> energies;
  num_states=overlaps.size();
  estep=0.6;
  max_energy=overlaps[num_states-1].energy;
  cout<<"Printing "<<num_states<<" states"<<endl;
  cout<<"Largest energy:"<<max_energy<<endl;
  cumulative=0;
  bin=0;
  cumulative_bin=0;
  last_e=0.;
  for(n=0;n<num_states;n++)
  {
    cumulative=cumulative+1;
    cumulative_bin=cumulative_bin+1;
    if((overlaps[n].energy-last_e)>estep)
    {
      l_density.push_back(cumulative_bin/(overlaps[n].energy-last_e));
      last_e=overlaps[n].energy;
      energies.push_back(overlaps[n].energy);
      bin=bin+1;
      cumulative_bin=0;
    }
    // misc1<<overlaps[n].energy<<"  "<<cumulative<<endl;
  }
  for(n=0;n<bin;n++)
  {
    *file<<energies[n]<<"  "<<l_density[n]<<endl;
  }
  //exit(0);
}
void Normalize(state *st,lagrange *lag)
{
  double norm=0;
  vec weights = zeros<vec>(lag->N);
  weights=conv_to <vec>::from(lag->w);
  norm=abs(dot((conj(st->wf_reduced)%st->wf_reduced) % (st->r_reduced%st->r_reduced), weights)*lag->a/2.);
  st->wf_reduced=st->wf_reduced/sqrt(norm);
  st->wf=st->wf/sqrt(norm);
} 
double LevelDensity(cx_mat gf,double en,double mass,double q1q2,int l,double width,lagrange* lag)
{
  double hbarx,ri,rj,factor;
  int i,j;
  complejo q,etac,f_val,df_val,h_val,dh_val,energy;
  if(en==0.) en=-0.000001;
  hbarx=HC*HC/(2.*AMU*mass);
  energy=complejo(en+I*width);
  q=sqrt(complejo(energy/hbarx)); // momentum
  etac=q1q2*mass*E2HC*AMU/(HC*q); // Sommerfeld parameter
  Coulomb_wave_functions cwf(true,l,etac);
  cx_mat G0matrix=zeros<cx_mat>(lag->N,lag->N); //Green's funcion of the free+point Coulomb Hamiltonian
  for(i=0;i<lag->N;i++)
  {
    ri=lag->a*lag->x[i];
    cwf.F_dF(q*ri,f_val,df_val);
    for(j=i;j<lag->N;j++)
      {
        rj=lag->a*lag->x[j];
        cwf.H_dH(1,q*rj,h_val,dh_val);
        G0matrix(i,j)=-lag->a*sqrt(lag->w[i]*lag->w[j]/4.)*(1./hbarx)*f_val*h_val/q;
        G0matrix(j,i)=G0matrix(i,j);
      }
  }
  // return 2.*(2.*l+1)*imag(trace(gf)-trace(G0matrix))/PI;
  // misc1<<en<<"  "<<-imag(2.*(2.*l+1)*trace(gf)/PI)<<"  "<<-imag(2.*(2.*l+1)*trace(G0matrix)/PI)<<"  "<<imag(2.*(2.*l+1)*trace(gf-G0matrix)/PI)<<endl;
  // misc1<<"  "<<-imag(2.*(2.*l+1)*trace(gf)/PI)<<"  "<<-imag(2.*(2.*l+1)*trace(G0matrix)/PI)<<"  "<<imag(2.*(2.*l+1)*trace(gf-G0matrix)/PI);
  return 2.*(2.*l+1)*imag(trace(gf)-trace(G0matrix))/PI;
}

// Averages the function function_in with a Lorentzian weight of width gamma. The averaging is performed 
// over the interval  wfactor*gamma, and it is stored in function_out.
void LorentzianAverage(vec energies,cx_vec function_in,cx_vec &function_out,double gamma,int lagpoints,double wfactor,int points)
{
  int n,m,index;
  double lag_box,en,delta;
  complejo f_int;
  lag_box=wfactor*gamma;
  lagrange lag(points,lagpoints,lag_box);
  lag.LagrangeBasis();
  if ((energies.size()!=function_in.size())||(energies.size()!=function_out.size()))
  {
    cout<<"Error: size mismatch in LorentzianAverage";
    exit(0);
  }
  delta=energies(5)-energies(4);
  for (m=0;m<energies.size();m++)
  {
    function_out(m)=0.;
    for (n=0;n<lag.N;n++)
    {
      en=energies[m]-lag.a/2.+lag.a*lag.x[n];
      // misc3<<energies[m]<<"  "<<en<<"  "<<endl;
      if(en>energies(0))
      {
        index=int(en/delta)-1;
        if (index<0) index=0.;
        if (index>energies.size()-1) index=index>energies.size()-1; 
        f_int=function_in(index);
        // if(m>0) f_int=interpolate(energies[m-1],energies[m],function_in[m-1],function_in[m],en);
        // if(m==0) f_int=function_in(0);
        // if (m>0) cout<<en<<"  "<<function_in[m-1]<<"  "<<function_in[m]<<"  "<<f_int<<endl;
        function_out(m)+=((gamma/PI)/((en-energies(m))*(en-energies(m))+gamma*gamma))*f_int*lag.w[n]*lag.a/2.;
      }
    }
  }
  // exit(0);
}
