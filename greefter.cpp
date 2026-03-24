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
int main(int argc,char* argv[]){ 
	if (argc != 2){
    cout << "Usage: " << argv[0] << " <parameters file>" << endl;
    return EXIT_FAILURE;
  }
  parameters parm;
  cout<<" Reading parameters from "<<argv[1]<<endl;
  const char* input=argv[1];
  ReadParameters(input,&parm);
  ofstream fp_out;
  fp_out.open(parm.fl_output);
  GFT(&parm);
  // capture(parm);
  // inelastic(parm);
  return 0;
}
/*
Implementation of the Green's Function Transfer formalism
*/
void  GFT(parameters *parm)
{
    ofstream fp_dp_cross(parm->fl_cross_dE);
    ofstream fp_dp_cross_dl(parm->fl_cross_dEdL);
    ofstream fp_cross_eb(parm->fl_cross_eb);
    ofstream fp_cross_eb_dL(parm->fl_cross_eb_dL);
    ofstream fp_cross_total(parm->fl_cross_total);
    ofstream fp_cross_direct(parm->fl_cross_direct);
    ofstream fp_cross_direct_dL(parm->fl_cross_direct_dL);
    ofstream fp_source(parm->fl_source);
    ofstream fp_hm(parm->fl_hm);
    ofstream fl_ps(parm->fl_ps);
    ofstream fl_cluster_wf(parm->fl_cluster_wf);
    ofstream fp_t_coefficients("t-coefficients.txt");
    ofstream fp_spectral("spectral_function.txt");
    ofstream fp_talys_pos("talys_positive.txt");
    ofstream fp_talys_neg("talys_negative.txt");
    ofstream fp_talys_norm("talys_normalized.txt");
    ofstream fp_yahfc("yahfc-distribution.txt");
    // YAHFC input.pop requires total energy count as first line
    fp_yahfc << int((parm->emax - parm->emin) / parm->estep + 0.5) << endl;
    ofstream fp_v0("potential0.txt");
    ofstream fp_v1("potential1.txt");
    ofstream fp_v2("potential2.txt");
    ofstream fp_v3("potential3.txt");
    ofstream fp_v4("potential4.txt");
    int l,A,n,m,nr,i,indx_mean_field,indx_coupling,indx_real_mean_field,j
    ,counting,lp,ld;
    double En,e_level,Ep,phc,kb,phase_factor,phase_factor_n,hbarx
    ,cross,cross_eb,Ed,Qval,kd,Z,a1,cut,kn,spectral,constant1,constant2,constant3,constant4,
    constant_eb,eta_a,eta_b,eta_n,ECM,EpCM,r,A_target,A_projectile,Z_projectile,mu_a,
    mass,mass_x,mass_b,mu_b,mu_x,mu_n,cross_direct,scale, 
    clebsh,factor,constant_direct;
    complejo sum,outgoing,phases;
    lagrange lag(parm->points,parm->lagpoints,parm->lag_box);
    lagrange lag_theta(parm->theta_points,15,PI);
    vector <state> chi_a(parm->lmax,state(parm->points,&lag));
    vector <state> chi_b(parm->lmax,state(parm->points,&lag));
    vector <state> chi_x(parm->lmax,state(parm->points,&lag));
    cx_vec ps,c,c_i;
    vec absorption,absorption_direct,cross_elastic_breakup;
    lag.LagrangeBasis();
    lag_theta.LagrangeBasis();
    cx_mat gf = zeros<cx_mat>(parm->lagpoints, parm->lagpoints);
    cx_mat phi_m = zeros<cx_mat>(2*parm->lmax+1,parm->lagpoints);
    cx_mat source_inc = zeros<cx_mat>(2*parm->lmax+1,parm->lagpoints);
    cx_mat hm_inc = zeros<cx_mat>(2*parm->lmax+1,parm->lagpoints);
    cx_mat elastic_inc = zeros<cx_mat>(2*parm->lmax+1,parm->lagpoints);
    cx_vec source = zeros<cx_vec>(parm->lagpoints);
    cx_vec elastic_breakup = zeros<cx_vec>(2*parm->lmax+1);
    cx_vec source_squared = zeros<cx_vec>(parm->lagpoints);
    cx_vec exp_delta_coulomb_a= zeros<cx_vec>(parm->lmax);
    cx_vec exp_delta_coulomb_b= zeros<cx_vec>(parm->lmax);
    cx_vec exp_delta_coulomb_x= zeros<cx_vec>(parm->lmax);
    cx_vec wronsk= zeros<cx_vec>(parm->lagpoints);
    vec weights = zeros<vec>(parm->lagpoints);
    cx_vec dumb = zeros<cx_vec>(parm->points);
    optical *v0=new optical(parm->points,parm->radius,parm->lagpoints);  
    optical *v1=new optical(parm->points,parm->radius,parm->lagpoints);
    optical *v2=new optical(parm->points,parm->radius,parm->lagpoints);
    optical *v3=new optical(parm->points,parm->radius,parm->lagpoints);
    optical *vxt=new optical(parm->points,parm->radius,parm->lagpoints);
    ps.zeros(parm->lmax);
    absorption.zeros(parm->lmax);
    absorption_direct.zeros(parm->lmax);
    cross_elastic_breakup.zeros(parm->lmax);
    c.zeros(parm->lagpoints);
    state *st=new state(parm->points,&lag);
    state *regular=new state(parm->points,&lag);
    state *irregular=new state(parm->points,&lag);
    state *phi_a=new state(parm->points,&lag);
    state *hm=new state(parm->points,&lag);
    weights=conv_to <vec>::from(lag.w);
    hbarx=HC*HC/(2.*AMU);
    phc=AMU/(8.*PI*PI*PI*HC*HC);
    A_target=parm->Z_target+parm->N_target;
    A_projectile=parm->Z_b+parm->Z_x+parm->N_b+parm->N_x;
    Z_projectile=parm->Z_b+parm->Z_x;
    mass_x=parm->Z_x+parm->N_x;
    mass_b=parm->Z_b+parm->N_b;
    ECM = (A_target* parm->energy_lab / (A_projectile + A_target));
    mu_a=A_projectile*A_target/(A_projectile+A_target);
    mu_b=(A_target + mass_x)*mass_b/(A_projectile + A_target);
    mu_x=mass_x*mass_b/(mass_x+mass_b);
    mu_n=mass_x*A_target/(mass_x+A_target);
    Qval=-parm->a_binding;
    kd=sqrt(mu_a*ECM/hbarx);
    eta_a=Z_projectile*parm->Z_target*mu_a*E2HC*AMU/(HC*kd);
    cut=1.e3;
    scale=10.;
    cout<<"****************************************************************"<<endl;
    if (!parm->only_direct) cout<<"************ Performing full GFT calculation *******************"<<endl;
    else cout<<"************ Performing only direct calculation ****************"<<endl;
    cout<<"****************************************************************"<<endl<<endl;

    cout<<"************ Massess and charges for a(=x+b)+target *******************"<<endl;
    cout<<"Projectile a=x+b:"<<endl;
    cout<<"x (absorbed): Z="<<parm->Z_x<<", N="<<parm->N_x<<endl;
    cout<<"b (detected): Z="<<parm->Z_b<<", N="<<parm->N_b<<endl;
    cout<<"Target:"<<endl;
    cout<<"Z="<<parm->Z_target<<", N="<<parm->N_target<<endl;
    cout<<"reduced masses: "<<endl;
    cout<<"target-a: "<<mu_a<<",  target-x: "<<mu_n<<",  residual-b: "<<mu_b<<",  x-b: "<<mu_x<<endl;
    cout<<"************************************************************************"<<endl;
    // for (n=0;n<4;n++)
    // {
    //   parm->potentials[n].Fill(&lag);
    //   parm->potentials[n].Fill(parm->points,parm->radius);
    // }
    // parm->potentials[0].AddCoulomb(parm->Z_target*Z_projectile);
    // parm->potentials[1].AddCoulomb((parm->Z_target+parm->Z_x)*parm->Z_b);
    // parm->potentials[2].AddCoulomb(parm->Z_target*parm->Z_x);
    // parm->potentials[3].AddCoulomb(parm->Z_b*parm->Z_x);

    // optical potential for projectile a (incoming)
    parm->potentials[0].Aprojectile=A_projectile;
    parm->potentials[0].Atarget=A_target;
    parm->potentials[0].Fill(&lag);
    parm->potentials[0].Fill(parm->points,parm->radius);
    parm->potentials[0].AddCoulomb(parm->Z_target*Z_projectile);
    v0->type="locnloc";
    v0->pot_reduced=parm->potentials[0].pot_reduced;
    v0->r_reduced=parm->potentials[0].r_reduced;
    v0->pot=parm->potentials[0].pot;
    v0->r=parm->potentials[0].r;
    v0->nlpot=zeros<cx_mat>(parm->points,parm->points);
    v0->nlpot_reduced=zeros<cx_mat>(lag.N,lag.N);
    //  optical potential for detected b-cluster (outgoing)
    parm->potentials[1].Aprojectile=mass_b;
    parm->potentials[1].Atarget=A_target+mass_x;
    parm->potentials[1].Fill(&lag);
    parm->potentials[1].Fill(parm->points,parm->radius);
    parm->potentials[1].AddCoulomb(parm->Z_b*(parm->Z_target+parm->Z_x));
    v1->type="locnloc";
    v1->pot_reduced=parm->potentials[1].pot_reduced;
    v1->r_reduced=parm->potentials[1].r_reduced;
    v1->pot=parm->potentials[1].pot;
    v1->r=parm->potentials[1].r;
    v1->nlpot=zeros<cx_mat>(parm->points,parm->points);
    v1->nlpot_reduced=zeros<cx_mat>(lag.N,lag.N);

    // (x-target) optical potential between absorbed cluster and target
    parm->potentials[2].Aprojectile=mass_x;
    parm->potentials[2].Atarget=A_target;
    parm->potentials[2].Fill(&lag);
    parm->potentials[2].Fill(parm->points,parm->radius);
    parm->potentials[2].AddCoulomb(parm->Z_target*parm->Z_x);
    v2->type="locnloc";
    v2->pot_reduced=parm->potentials[2].pot_reduced;
    v2->r_reduced=parm->potentials[2].r_reduced;
    v2->pot=parm->potentials[2].pot;
    v2->r=parm->potentials[2].r;
    v2->nlpot=zeros<cx_mat>(parm->points,parm->points);
    v2->nlpot_reduced=zeros<cx_mat>(lag.N,lag.N);


    //  binding potential for 2-cluster projectile a
    parm->potentials[3].Aprojectile=mass_b;
    parm->potentials[3].Atarget=mass_x;
    parm->potentials[3].Fill(&lag);
    parm->potentials[3].Fill(parm->points,parm->radius);
    parm->potentials[3].AddCoulomb(parm->Z_b*parm->Z_x);
    v3->type="locnloc";
    v3->pot_reduced=parm->potentials[3].pot_reduced;
    v3->r_reduced=parm->potentials[3].r_reduced;
    v3->pot=parm->potentials[3].pot;
    v3->r=parm->potentials[3].r;
    v3->nlpot=zeros<cx_mat>(parm->points,parm->points);
    v3->nlpot_reduced=zeros<cx_mat>(lag.N,lag.N);
    for (l=0;l<parm->lmax;l++)
    {
      chi_a[l].l=l;
      chi_a[l].energy=ECM;
      ps(0)=chi_a[l].GenScatt(mu_a,parm->Z_target*Z_projectile,v0,&lag,c);
      Expand(&chi_a[l],&lag,c);
      // Write(chi_a[l].r,chi_a[l].wf,&misc1);
      // exit(0);
      exp_delta_coulomb_a[l] = exp(I*(deltac(l,eta_a)));
    }

    phi_a->l=0;
    phi_a->nodes=0;
    phi_a->energy=-parm->a_binding;
    GenerateSPWF(v3,phi_a,parm,mu_x,&lag);
    hm->r=phi_a->r;
    hm->r_reduced=phi_a->r_reduced;
    st->r=phi_a->r;
    st->r_reduced=phi_a->r_reduced;
    if (parm->kondel)
    {
      cout<<endl<<endl<<"+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++"<<endl;
      cout<<"++  overwriting input potentials 1,2 with KD optical potentials  ++"<<endl;
      cout<<"+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++"<<endl;
    }
    for(Ep=parm->emin;Ep<parm->emax;Ep+=parm->estep)
    {     
      EpCM = (A_target+mass_x)* Ep / (A_projectile + A_target);
      En = ECM-EpCM+Qval;
      kb=sqrt(mu_b*EpCM/hbarx);
      kn=sqrt(mu_n*abs(En)/hbarx);
      phase_factor=mu_b*AMU*kb/(8.*PI*PI*PI*HC*HC); 
      phase_factor_n=mu_n*AMU*kn/(8.*PI*PI*PI*HC*HC);
      // units: MeV^{-1} fm^{-3}
      constant1=32*pow(PI,2.5)*AMU*mu_n/(kb*kd*HC*HC);
      // units: MeV^{-1} fm^{2}
      constant2=0.25*mu_a*mu_b*kb*AMU*AMU/(PI*PI*PI*HC*HC*HC*HC*kd);
      // units: MeV^{-2} fm^{-4}
      constant3=16*pow(PI,2.5)/(kb*kd);
      // units: fm^{2}
      constant4=64*pow(PI,3.5)/(kb*kd*kn);
      // units: MeV^{-1} fm^{2} 
      constant_eb=phase_factor_n*phase_factor*2.*PI*mu_a*AMU/(HC*HC*kd);
      // units: MeV^{-3} fm^{-7}
      eta_b=parm->Z_b*(parm->Z_target+parm->Z_x)*mu_b*E2HC*AMU/(HC*kb);
      eta_n=parm->Z_x*parm->Z_target*mu_b*E2HC*AMU/(HC*kb);
      cross=0.;
      cross_direct=0.;
      cross_eb=0.;
      constant_direct=2.*PI*mu_n*AMU/(HC*HC*kn);
      fp_dp_cross_dl<<Ep<<"  "<<En;
      fp_cross_direct_dL<<Ep<<"  "<<En;
      fp_cross_eb_dL<<Ep<<"  "<<En;
      fp_spectral<<En;
      if (parm->kondel)
      {
        KoningDelaroche(En,parm->N_target,parm->Z_target,v2,true,&lag,parm->points,parm->radius);
        KoningDelaroche(EpCM,parm->N_target,parm->Z_target,v1,false,&lag,parm->points,parm->radius);
      }
      v1->AddCoulomb(parm->Z_target);
      Write(v0->r,v0->pot,&fp_v0);
      Write(v1->r,v1->pot,&fp_v1);
      Write(v2->r,v2->pot,&fp_v2);
      Write(v3->r,v3->pot,&fp_v3);
      cout<<endl<<"Energy of cluster b (detected): "<<Ep<<" MeV. Energy of cluster x (absorbed): "<<En<<" MeV"<<endl;
      for (l=0;l<parm->lmax;l++)
      {
        chi_b[l].l=l;
        chi_b[l].energy=EpCM;
        ps(0)=chi_b[l].GenScatt(mu_b,parm->Z_b*(parm->Z_target+parm->Z_x),v1,&lag,c);
        Expand(&chi_b[l],&lag,c);
        // exit(0);
        // Write(chi_b[l].r,chi_b[l].wf,&misc2);
        exp_delta_coulomb_b[l] = exp(I*(deltac(l,eta_b)));
        chi_x[l].l=l;
        chi_x[l].energy=En;
        ps(0)=chi_x[l].GenScatt(mu_n,parm->Z_x*parm->Z_target,v2,&lag,c);
        // Write(chi_x[l].r_reduced,chi_x[l].wf_reduced,&misc3);
        exp_delta_coulomb_x[l] = exp(I*(deltac(l,eta_n)));
      }
      // Broadening(chi_a,chi_b,*phi_a,0,&lag,&lag_theta,parm);
      spectral=0.;
      for (l=parm->lmin;l<parm->ltransfer;l++)
      {
          //cout<<"   L: "<<l<<endl;
          absorption(l)=0.;
          ps(l)=0.;
          source_squared.zeros();
          regular->energy=En;
          regular->l=l;
          st->energy=En;
          st->l=l;
          if(En>0.) regular->GenScatt(mu_n,parm->Z_x*(parm->Z_target),v2,&lag,c);
          if (!parm->only_direct) SuperGreen(mu_n,parm->Z_x*parm->Z_target,v2,&lag,l,En,gf,parm->width,v2->radcoul);
          spectral+=LevelDensity(gf,En,mu_b,parm->Z_x*(parm->Z_target),l,parm->width,&lag);
          fp_spectral<<"  "<<spectral<<"  "<<imag(trace(gf));
          absorption(l)=0.;
          absorption_direct(l)=0.;
          cross_elastic_breakup(l)=0.;
          if (!parm->only_direct)
          {
            for(lp=parm->lmin;lp<parm->lmax;lp++)
            {
              st->wf_reduced.zeros();
              phi_m.zeros();
              source_inc.zeros();
              hm_inc.zeros();
              elastic_inc.zeros();
              elastic_breakup.zeros();
              for(ld = abs(l - lp); (ld <= l + lp) && (ld < parm->lmax); ld++)
              {   
                SourcePrior(source,hm->wf_reduced,&chi_a[ld],&chi_b[lp],phi_a,v2,v1,v0,l,&lag,&lag_theta,parm);         
                for(m=-lp;m<=lp;m++)
                {
                  phases=ClebsGordan(lp,-m,ld,0,l,-m)*exp_delta_coulomb_a[ld]*exp_delta_coulomb_b[lp]*pow(I,ld-lp)*pow(-1.,l)*
                      sqrt((2.*ld+1.)/(2.*l+1.));
                  for(i=0;i<lag.N;i++)
                  {
                    factor=sqrt(2./(lag.a*lag.w[i]));
                    source_inc(m+lp,i)+=constant1*phases*source(i);
                    hm_inc(m+lp,i)+=constant3*phases*hm->wf_reduced(i)*lag.xr[i];
                    if (En>0.) elastic_inc(m+lp,i)+=constant3*phases*source(i);
                    // misc4<<lag.xr[i]<<"  "<<real(source_inc(m+lp,i))<<"  "<<imag(source_inc(m+lp,i))<<"  "<<abs(source_inc(m+lp,i))<<endl;
                  }
                }
              }
              // exit(0);
              for(m=-lp;m<=lp;m++)
              {
                sum=0.;
                for(i=0;i<lag.N;i++)
                {
                  for(j=0;j<lag.N;j++)
                  {
                    phi_m(m+lp,i)+=(HC*HC/(2.*AMU*mu_n))*gf(i,j)*source_inc(m+lp,j)*lag.xr[j]*sqrt(lag.w[j]/lag.w[i]);
                  }
                  phi_m(m+lp,i)+=hm_inc(m+lp,i);
                  sum+=elastic_inc(m+lp,i)*lag.w[i]*lag.xr[i]*chi_x[l].wf_reduced[i];
                  // elastic_breakup(m+lp)+=4.*PI*elastic_inc(m+lp,i)*chi_x[l].wf_reduced[i]*lag.xr[i]*lag.w[i]*lag.a/(2.*kn);
                  // cout<<"moment: "<<kn<<endl;
                  // misc2<<lag.xr[i]<<"  "<<abs(elastic_inc(m+lp,i)*chi_x[l].wf_reduced[i])*lag.xr[i]<<"  "<<abs(sum)<<endl;
                  // misc3<<lag.xr[i]<<"  "<<abs(elastic_inc(m+lp,i)*chi_x[l].wf_reduced[i]*lag.xr[i]*lag.w[i])<<"  "<<abs(chi_x[l].wf_reduced[i]*lag.xr[i])<<endl;
                }
                elastic_breakup(m+lp)=4.*PI*sum*lag.a/(2.*kn);
                // cout<<" final: "<<elastic_breakup(m+lp)<<endl;
              }
              // exit(0);
              for (m=-lp;m<=lp;m++)
              {
                cross_elastic_breakup(l)+=abs(elastic_breakup(m+lp))*abs(elastic_breakup(m+lp));
                for(i=0;i<lag.N;i++)
                {
                  absorption(l)+=abs(imag(v2->pot_reduced(i))*weights(i)*conj(phi_m(m+lp,i))*phi_m(m+lp,i))*lag.a/2.;                 
                  for (j=0;j<lag.N;j++)
                  {
                    absorption(l)+=abs(imag(v2->nlpot_reduced(i,j))*conj(phi_m(m+lp,i))*phi_m(m+lp,j))*weights[i]*weights[j]*lag.a*lag.a/4.;
                  }
                }
              }
            }
          }
        if (En>0.)
        {
          for (i=0;i<lag.N;i++)
          {
            absorption_direct(l)+=abs(imag(v2->pot_reduced(i))*weights(i)*conj(regular->wf_reduced(i))*regular->wf_reduced(i))*lag.a*lag.xr[i]*lag.xr[i]/2.;
            for (j=0;j<lag.N;j++)
            {
             absorption_direct(l)+=abs(imag(v2->nlpot_reduced(i,j))*conj(regular->wf_reduced[i])*
                regular->wf_reduced[j])*weights[i]*weights[j]*lag.a*lag.a/4.; 
            }
          }
        }
        cross+=absorption(l)*constant2*scale;
        if(En>0.)  cross_eb+=cross_elastic_breakup(l)*constant_eb*scale;
        // if(En>0.)  cross_eb+=constant_eb;
        cout<<"transferred orbital angular momentum: "<<l<<"  absorption cross section: "<<absorption(l)*constant2*scale<<" mb/MeV   "
        <<"  elastic breakup cross section: "<<cross_elastic_breakup(l)*constant_eb*scale<<" mb/MeV"<<endl;
        cross_direct+=absorption_direct(l)*constant_direct*scale;
        fp_t_coefficients<<absorption(l)*st->k*st->k/PI<<"  ";
        fl_ps<<l<<"  "<<real(ps(l))<<"  "<<imag(ps(l))<<"  "<<abs(ps(l))<<endl;
        fp_dp_cross_dl<<"  "<<absorption(l)*constant2*scale;
        fp_cross_direct_dL<<"  "<<absorption_direct(l)*constant_direct*scale;
        fp_cross_eb_dL<<"    "<<cross_elastic_breakup(l)*phase_factor_n*phase_factor*scale*2.*PI*mu_n*AMU/(HC*HC*kn);
      }
      fp_spectral<<endl;
      fp_dp_cross_dl<<endl;
      fp_cross_direct_dL<<endl;
      fp_cross_eb_dL<<endl;
      fp_dp_cross<<Ep<<"  "<<En<<"  "<<cross<<endl;
      fp_cross_direct<<Ep<<"  "<<En<<"  "<<cross_direct<<endl;
      fp_cross_eb<<Ep<<"  "<<En<<"  "<<cross_eb<<endl;
      fp_cross_total<<Ep<<"  "<<En<<"  "<<cross_eb+cross<<endl;
      fp_t_coefficients<<endl;
      // Statistical j-split: sigma_{l,j=l+1/2} and sigma_{l,j=l-1/2}
      {
        double *lmas   = new double[parm->ltransfer + 1];
        double *lmenos = new double[parm->ltransfer + 1];
        double *t_mas  = new double[parm->ltransfer + 1];
        double *t_menos= new double[parm->ltransfer + 1];
        for (l = 0; l < parm->ltransfer; l++)
        {
          double sigma_l = absorption(l) * constant2 * scale;
          if (l == 0)
          {
            lmas[l]   = sigma_l;
            lmenos[l] = 0.;
          }
          else
          {
            lmas[l]   = double(2*l+2) / double(2*(2*l+1)) * sigma_l;
            lmenos[l] = double(2*l)   / double(2*(2*l+1)) * sigma_l;
          }
          t_mas[l]   = lmas[l]   * kn * kn / PI;
          t_menos[l] = lmenos[l] * kn * kn / PI;
        }
        TalysInput(lmenos, lmas, En, parm, &fp_talys_neg, &fp_talys_pos, &fp_talys_norm, parm->J_A, parm->parity_A);
        YahfcInput(t_menos, t_mas, En, parm, &fp_yahfc, parm->J_A, parm->parity_A);
        delete[] lmas;
        delete[] lmenos;
        delete[] t_mas;
        delete[] t_menos;
      }
      counting++;
      // exit(0);
    }   
}
void HusseinMcVoy(parameters* parm,lagrange* lag,state *chi_p,state *chi_d,state *phi_d,state *hm)
{
    int i;
    for(i=0;i<lag->N;i++)
    {
        hm->r_reduced(i)=chi_p->r_reduced(i);
        hm->wf_reduced(i)=chi_p->wf_reduced(i)*chi_d->wf_reduced(i);
    }
}

void SourceTerm(parameters* parm,lagrange* lag,nlpotential* V, cx_vec &source,state *hm)
{
    int i;
    for(i=0;i<lag->N;i++)
    {
        source(i)=V->pot_reduced(i)*hm->wf_reduced(i);
    }
}
/* 
Returns the reduced source term 'source' for the GFT calculation, as well as the Hussein-McVoy term 'hm'.
The units are source~MeV*fm^{-1/2}; hm~fm^{-1/2}  
*/
void SourcePrior(cx_vec &source,cx_vec &hm, state *f, state *g, state *u, nlpotential *v,nlpotential *vb, 
  nlpotential *va, int l,lagrange* lag,lagrange* lag_theta,parameters *parm)
{
	int n0, n1, n2, m, lp, ld,index,size;
	double rAp, theta, rd, rdx, rdz, rpnx, rpnz, rpn, seno, coseno, coseno_d,
		km,rAn,rBp,rBpx,rBpz,delta,rBn,A_target,mass_x;
	complejo fl, gl, ud, coupling, corepot, inpot, remnant, vpn, suma, sumanon, sumanonZR, N0,
    vvb,vva;
	ld = f->l;
	lp = g->l;
  A_target=parm->Z_target+parm->N_target;
  mass_x=parm->Z_x+parm->N_x;
	km = (A_target+ mass_x) / A_target;
  delta=v->r[2]-v->r[1];
  remnant=0.;
  size=f->r.size();
  // Precompute coupling table: ctable[n2*(mmax+1)+mm] = CG_coeff(mm) * P_lp^mm(cos(theta_n2))
  // Eliminates CG and P_lp evaluations from the inner triple loop (only P_ld remains at runtime).
  int mmax = (lp < ld) ? lp : ld;
  int ntheta = lag_theta->N;
  vector<double> ctable(ntheta * (mmax+1), 0.0);
  {
    vector<double> cg_coeff(mmax+1, 0.0);
    cg_coeff[0] = ClebsGordan(lp, 0, ld, 0, l, 0);
    for (int mm = 1; mm <= mmax; mm++)
      cg_coeff[mm] = pow(-1., mm) * (ClebsGordan(lp, mm, ld, -mm, l, 0) + ClebsGordan(lp, -mm, ld, mm, l, 0));
    for (int nn2 = 0; nn2 < ntheta; nn2++) {
      double cth = cos(lag_theta->xr[nn2]);
      for (int mm = 0; mm <= mmax; mm++)
        ctable[nn2*(mmax+1) + mm] = cg_coeff[mm] * gsl_sf_legendre_sphPlm(lp, mm, cth);
    }
  }
  for(n0=0;n0<lag->N;n0++)
  {
    suma = 0.;
    sumanon = 0.;
    sumanonZR = 0.;
    rBn=lag->xr[n0];
    rAn = km * rBn;
    vpn=v->pot_reduced[n0];
    // misc4<<rAn<<"  "<<abs(vpn)<<endl;
    // misc2<<rBn<<"  ++++++++++++++++++++++++++++"<<endl;
    for (n1 = 0; n1 <lag->N; n1++)
    {
      rAp = lag->xr[n1];
      for (n2 = 0; n2 < lag_theta->N; n2++)
      {
        theta = lag_theta->xr[n2];
        seno = sin(theta);
        coseno = cos(theta);
        rdx = 0.5 * (rAp * seno);
        rdz = 0.5 * (rAp * coseno + rAn);
        rd = sqrt(rdx * rdx + rdz * rdz);
        rpnx = -rAp * seno;
        rpnz = rAn - rAp * coseno;
        rpn = sqrt(rpnx * rpnx + rpnz * rpnz);
        coseno_d = rdz / rd;
        rBpx = rAp * seno;
        rBpz = (-1. / A_target) * rBn + rAp * coseno;
        rBp = sqrt(rBpx * rBpx + rBpz * rBpz);
        index=int(rBp/delta)-1;
        if (index>=size) index=g->wf.size()-1;
        if (index<=0) index=0;
        gl=g->wf(index);
        vvb=vb->pot(index);
        // misc1<<rBp<<"  "<<vb->r(index)<<"  "<<abs(vvb)<<endl;
        index=int(rd/delta)-1;
        // if (n0==1) misc5<<"index: "<<index<<"  radio: "<<rd<<"  size: "<<size<<"  true: "<<(index>=size)<<endl;
        if (index>=size) index=g->wf.size()-1; 
        // if (n0==1) misc5<<"index: "<<index<<"  radio: "<<rd<<endl;
        if (index<=0) index=0;
        // if (n0==1) misc5<<"index: "<<index<<"  radio: "<<rd<<endl;
        fl=f->wf(index);
        vva=va->pot(index);
        // if (n0==1) misc5<<"index: "<<index<<"  radio: "<<rd<<"  radio 2: "<<f->r(index)<<endl<<endl;
        // misc2<<rd<<"  "<<va->r(index)<<"  "<<abs(vva)<<endl;
        index=int(rpn/delta)-1;
        if (index>=size) index=g->wf.size()-1;
        if (index<=0) index=0;
        ud=u->wf(index);
        {
          double ac = 0.;
          for (int mm = 0; mm <= mmax; mm++)
            ac += ctable[n2*(mmax+1) + mm] * gsl_sf_legendre_sphPlm(ld, mm, coseno_d);
          coupling = ac;
        }
        if (parm->remnant) remnant=vva;
        suma += rBp * seno * fl * gl * ud * (vpn+vvb-remnant)* coupling *
            lag->w[n1]*lag_theta->w[n2]/ (rd);
        sumanon += rBp * seno * fl * gl * ud * coupling *
              lag->w[n1]*lag_theta->w[n2]/ (rd);
        // misc3<<rAn<<"  "<<rd<<"  "<<rBp<<"  "<<rAp<<"  "<<rpn<<"  "<<abs(suma)<<"  "<<abs(vpn)<<"  "<<abs(fl)
        // <<"  "<<abs(gl)<<"  "<<abs(ud)<<"  "<<abs(coupling)<<"  "<<abs(vvb)<<"  "<<abs(remnant)<<"  "<<abs(vpn+vvb-remnant)<<endl;
      }
    }
    source[n0]=suma*lag->a*lag_theta->a/4.;
    hm[n0]=sumanon*lag->a*lag_theta->a/4.;
    // misc4<<rAn<<"  "<<real(source(n0))<<"  "<<imag(source(n0))<<"  "<<abs(source(n0))<<endl;
  }
  // exit(0);
}
///////////////////////////////////////////////////////////////////////////////////////////////////////////
//                                                                                                       //
//             [Y^lp(costheta)Y^ld(costheta_d)]^l_0                                                      //
//                                                                                                       //
///////////////////////////////////////////////////////////////////////////////////////////////////////////
complejo AngularCoupling(int lp, int ld, int l, double costheta, double costheta_d)
{
	if (l > lp + ld)
		Error("l>lp+ld in AngularCoupling");
	if (l < abs(lp - ld))
		Error("l<lp-ld in AngularCoupling");
	int mlp;
	complejo suma = 0.;
	suma += ClebsGordan(lp, 0, ld, 0, l, 0) * gsl_sf_legendre_sphPlm(lp, 0, costheta) *
			gsl_sf_legendre_sphPlm(ld, 0, costheta_d);
	for (mlp = 1; mlp <= lp; mlp++)
	{
		if (mlp <= ld)
			suma += pow(-1., mlp) * gsl_sf_legendre_sphPlm(lp, mlp, costheta) *
					gsl_sf_legendre_sphPlm(ld, mlp, costheta_d) * (ClebsGordan(lp, mlp, ld, -mlp, l, 0) + ClebsGordan(lp, -mlp, ld, mlp, l, 0));
	}
	return suma;
}
/***************************************************************
 * Generates Clebsh-Gordan <l1 m1 l2 m2|J M>
 ***************************************************************/
double ClebsGordan(float l1,float m1,float l2,float m2,float J,float M)
{
  double cg;
  if ((abs(l1-l2)>J) || (l1+l2<J)) return 0.;
  if (abs(m1)>l1) return 0.;
  if (abs(m2)>l2) return 0.;
  if (m1+m2!=M) return 0.;
  cg=pow(-1.,l1-l2+M)*sqrt(2.*J+1.)*gsl_sf_coupling_3j (int(2.*l1),int(2.*l2),int(2.*J),int(2.*m1),int(2.*m2),-int(2.*M));
  return cg;
}
double SumClebsh(float l1,float l2,float l3)
{
  double sum=0.;
  int m;
  for (m=-l1;m<=l1;m++)
  {
    if (abs(m)<=l3) sum+=ClebsGordan(l1,-m,l2,0.,l3,-m);
  }
  return sum;
}

/*******************************************
 * Tests that Green's function is inverse of
 * Hamiltonian 
*/
void TestGreen(cx_mat &Hmatrix,lagrange *lag,cx_mat &Gmatrix,int points)
{
  srand (time(NULL));
  cx_vec c = zeros<cx_vec>(lag->N);
  cx_vec cp = zeros<cx_vec>(lag->N);
  state *st1=new state(points,lag);
  state *st2=new state(points,lag);
  cx_mat Inverse = zeros<cx_mat>(lag->N,lag->N);
  int n,i,j;
  for (n=0;n<lag->N;n++)
  {
    c(n)=double(rand())+I*double(rand());
  }
  Inverse=Gmatrix*Hmatrix;
  cp=Inverse*c;
  Expand(st1,lag,c);
  Expand(st2,lag,cp);
  Write(st1->r,st1->wf,&misc1);
  Write(st1->r,st2->wf,&misc2);
  WriteDiagonal(lag->xr,Inverse,&misc3);
  exit(0);
}
////////////////////////////////////////////////////////
//                                                    //
//       Koning-Delaroche Optical Potential           //
//                                                    //
////////////////////////////////////////////////////////
void KoningDelaroche(double E,double N,double Z,optical* V,bool neutron,lagrange* lag,
  int points,double radius)
{
   misc1<<" Koning ++++++++++++++++++++++++++++++++ "<<"\n";
	double A=N+Z;
	double v1p,v2p,v3p,v4p,wp1,wp2,dp1,dp2,dp3,vpso1,vpso2,wpso1,wpso2,rC,Vc,
	Epf,Vv,Wv,rV,aV,Wd,rD,aD,rSO,aSO,rwd,awd,radioV,radioW,radioWd,radio_coul,
	derivada,Wdd,delta_E,Vso,Wso,radioSO,ls,alpha,DVc;
	ofstream fp("KDPotential.txt");
	fp<<"Lab Energy: "<<E<<" MeV. N: "<<N<<". Z: "<<Z<<endl;
	fp<<"*********************************************"<<endl<<endl;
  V->Aprojectile=1.;
  V->Atarget=A;
	alpha=(N-Z)/A;
	v1p=59.30+(21.*(N-Z)/A)-0.024*A;
	v2p=0.007067+4.23e-6*A;
	v3p=1.729e-5+1.136e-8*A;
	v4p=7e-9;
	wp1=14.667+0.009629*A;
	wp2=73.55+0.0795*A;
	dp1=16.0+16.*(N-Z)/A;
	dp2=0.0180+0.003802/(1+ exp((A-156.)/8.));
	dp3=11.5;
	vpso1=5.922+0.0030*A;
	vpso2=0.0040;
	wpso1=-3.1;
	wpso2=160.;
	rC=1.198+0.697*pow(A,(-2./3.))+12.994*pow(A,(-5./3.));
	Vc=(1.73/rC)*Z*pow(A,-0.333333333333);
	Epf=-8.4075 + 0.01378*A;
	Vv=v1p*(1.-v2p*(E-Epf)+v3p*(E-Epf)*(E-Epf)-v4p*(E-Epf)*(E-Epf)*(E-Epf))
			+Vc*v1p*(v2p-2.*v3p*(E-Epf)+3.*v4p*(E-Epf)*(E-Epf));
	Wv=wp1*(E-Epf)*(E-Epf)/((E-Epf)*(E-Epf)+wp2*wp2);
	rV=1.3039-0.4054*pow(A,(-1./3.));
	aV=0.6778-1.487e-4*A;
	Wd=exp(-dp2*(E-Epf))*dp1*(E-Epf)*(E-Epf)/((E-Epf)*(E-Epf)+dp3*dp3);
	rD=1.3424-0.01585*pow(A,(1./3.));
	aD=0.5187+5.205e-4*A;
	rwd=1.3424-0.01585*pow(A,(1./3.));
	awd=0.5187+5.205e-4*A;
	Vso=vpso1*exp(-vpso2*(E-Epf));
	Wso=wpso1*(E-Epf)*(E-Epf)/((E-Epf)*(E-Epf)+wpso2*wpso2);
	radioSO=1.1854-0.647*pow(A,-1./3.);
	aSO=0.59;
	radioV=rV*pow(A,0.33333333333333);
	radioSO=radioSO*pow(A,0.33333333333333);
	radioW=rV*pow(A,0.33333333333333);
	radioWd=rwd*pow(A,0.33333333333333);
	radio_coul=rC*pow(A,0.33333333333333);
  if (!neutron)
	{
    V->V=Vv;
    V->Vso=2.*Vso;
    V->W=Wv;
    V->Wd=Wd;
    V->aV=aV;
    V->aW=aV;
    V->aWd=awd;
    V->aso=aSO;
    V->radV=rV;
    V->radW=rV;
    V->radso=radioSO/pow(A,0.33333333333333);
    V->radWd=rwd;
    V->radcoul=rC;
    fp<<"Protons: "<<endl<<endl;
    fp<<"RealVolumen "<<Vv<<endl<<
        "ImaginarioVolumen  "<<Wv<<endl<<
        "RealSpinOrbita  "   <<Vso<<endl<<
        "ImaginarioSpinOrbita	"<<0.<<endl<<
        "ImaginarioSuperficie  " <<Wd<<endl<<
        "RadioRealVolumen  "   <<rV<<endl<<
        "RadioCoulomb  "            <<rC<<endl<<
        "RadioImaginarioVolumen  "       <<rV<<endl<<
        "DifusividadRealVolumen  "         <<aV<<endl<<
        "DifusividadImaginarioVolumen  "   <<aV<<endl<<
        "RadioSpinOrbita    "         	<<radioSO<<endl<<
        "DifusividadSpinOrbita  "       <<aSO<<endl<<
        "RadioImaginarioSuperficie  "          <<rwd<<endl<<
        "DifusividadImaginarioSuperficie "    <<awd<<endl;
  }

	v1p=59.30-21.*(N-Z)/A-0.024*A;
	v2p=0.007228-1.48e-6*A;
	v3p=1.994e-5-2.e-8*A;
	v4p=7.e-9;
	wp1=12.195+0.0167*A;
	wp2=73.55+0.0795*A;
	dp1=16.0-16*(N-Z)/A;
	dp2=0.0180+0.003802/(1.+ exp((A-156.)/8.));
	dp3=11.5;
	vpso1=5.922+0.0030*A;
	vpso2=0.0040;
	wpso1=-3.1;
	wpso2=160.;
	rC=1.198+0.697*pow(A,(-2./3.))+12.994*pow(A,(-5./3.));
	Vc=1.73/(rC*Z*pow(A,-0.333333333333));
	Epf=-11.2814+0.02646*A;

	Vv=v1p*(1.-v2p*(E-Epf)+v3p*(E-Epf)*(E-Epf)-v4p*(E-Epf)*(E-Epf)*(E-Epf));
	Wv=wp1*(E-Epf)*(E-Epf)/((E-Epf)*(E-Epf)+wp2*wp2);
	rV=1.3039-0.4054*pow(A,(-1./3.));
	aV=0.6778-1.487e-4*A;
	Wd=exp(-dp2*(E-Epf))*dp1*(E-Epf)*(E-Epf)/((E-Epf)*(E-Epf)+dp3*dp3);
	rD=1.3424-0.01585*pow(A,(1./3.));
	aD=0.5446-1.656e-4*A;
	rwd=1.3424-0.01585*pow(A,(1./3.));
	awd=0.5446-1.656e-4*A;
	Vso=vpso1*exp(-vpso2*(E-Epf));
	Wso=wpso1*(E-Epf)*(E-Epf)/((E-Epf)*(E-Epf)+wpso2*wpso2);
	radioSO=1.1854-0.647*pow(A,-1./3.);
	aSO=0.59;




	radioV=rV*pow(A,0.33333333333333);
	radioSO=radioSO*pow(A,0.33333333333333);
	radioW=rV*pow(A,0.33333333333333);
	radioWd=rwd*pow(A,0.33333333333333);
	radio_coul=rC*pow(A,0.33333333333333);
  if(neutron)
	{
    V->V=Vv;
    V->Vso=2.*Vso;
    V->W=Wv;
    V->Wd=Wd;
    V->aV=aV;
    V->aW=aV;
    V->aWd=awd;
    V->aso=aSO;
    V->radV=rV;
    V->radW=rV;
    V->radso=radioSO/pow(A,0.33333333333333);
    V->radWd=rwd;
    V->radcoul=rC;

    fp<<"Neutrons: "<<endl<<endl;
    fp<<"RealVolumen "<<Vv<<endl<<
        "ImaginarioVolumen  "<<Wv<<endl<<
        "RealSpinOrbita  "   <<Vso<<endl<<
        "ImaginarioSpinOrbita	"<<0.<<endl<<
        "ImaginarioSuperficie  " <<Wd<<endl<<
        "RadioRealVolumen  "   <<rV<<endl<<
        "RadioCoulomb  "            <<rC<<endl<<
        "RadioImaginarioVolumen  "       <<rV<<endl<<
        "DifusividadRealVolumen  "         <<aV<<endl<<
        "DifusividadImaginarioVolumen  "   <<aV<<endl<<
        "RadioSpinOrbita    "         	<<radioSO<<endl<<
        "DifusividadSpinOrbita  "       <<aSO<<endl<<
        "RadioImaginarioSuperficie  "          <<rwd<<endl<<
        "DifusividadImaginarioSuperficie "    <<awd<<endl;
  }
  V->Fill(lag);
  V->Fill(points,radius);
  // Write(V->r,V->pot,&misc1);
  // exit(0);
  fp.close();
  }

double AngularCoupling_2(int l1,int l2,int l3,int l4,int K,double coseno1,double coseno2,double coseno3)
{
  int M,m;
  double suma=0.;
  double suma_M=0.;
  double fase;
  if (K<fabs(l1-l2)||K<fabs(l3-l4)) return 0.;
  for(m=-l3;m<=l3;m++)
	{
      if(abs(m)<=l4)
		{
          if(m<=0) suma_M+=pow(-1.,l3-l4)*sqrt(2.*K+1.)*gsl_sf_coupling_3j(2*l3,2*l4,2*K,2*m,-2*m,0)*
                     pow(-1., m)*gsl_sf_legendre_sphPlm(l3,abs(m),coseno1)*pow(-1.,-m)*gsl_sf_legendre_sphPlm(l4,abs(-m),coseno2);
          if(m>0) suma_M+=pow(-1.,l3-l4)*sqrt(2.*K+1.)*gsl_sf_coupling_3j(2*l3,2*l4,2*K,2*m,-2*m,0)*
                    gsl_sf_legendre_sphPlm(l3,abs(m),coseno1)*gsl_sf_legendre_sphPlm(l4,abs(-m),coseno2);
		}
	}
  suma=pow(-1.,l1-l2)*sqrt(2.*K+1.)*gsl_sf_coupling_3j(2*l1,2*l2,2*K,0,0,0)*suma_M*
    gsl_sf_legendre_sphPlm(l2,0,coseno3);
  suma=0.;
  suma_M=0.;
  for(M=-K;M<=K;M++)
	{
      suma_M=0.;
      for(m=-l3;m<=l3;m++)
		{
          if(abs(M-m)<=l4)
			{
              if(m<=0 && ((M-m)<=0)) suma_M+=ClebsGordan(l3,m,l4,M-m,K,M)*
                                       pow(-1., m)*gsl_sf_legendre_sphPlm(l3,abs(m),coseno1)*pow(-1.,M-m)*gsl_sf_legendre_sphPlm(l4,abs(M-m),coseno2);
              if(m<=0 && ((M-m)>0)) suma_M+=ClebsGordan(l3,m,l4,M-m,K,M)*
                                      pow(-1., m)*gsl_sf_legendre_sphPlm(l3,abs(m),coseno1)*gsl_sf_legendre_sphPlm(l4,abs(M-m),coseno2);
              if(m>0 && ((M-m)<=0)) suma_M+=ClebsGordan(l3,m,l4,M-m,K,M)*
                                      gsl_sf_legendre_sphPlm(l3,abs(m),coseno1)*pow(-1.,M-m)*gsl_sf_legendre_sphPlm(l4,abs(M-m),coseno2);
              if(m>0 && ((M-m)>0)) suma_M+=ClebsGordan(l3,m,l4,M-m,K,M)*
                                     gsl_sf_legendre_sphPlm(l3,abs(m),coseno1)*gsl_sf_legendre_sphPlm(l4,abs(M-m),coseno2);
			}
		}
      fase=pow(-1.,M);
      fase=1.;
      suma_M*=fase;
      if(l2>=abs(M) && M>=0) suma+=ClebsGordan(l1,0,l2,M,K,M)*suma_M*
                               gsl_sf_legendre_sphPlm(l2,M,coseno3);
      if(l2>=abs(M) && M<0) suma+=pow(-1.,M)*ClebsGordan(l1,0,l2,M,K,M)*suma_M*
                              gsl_sf_legendre_sphPlm(l2,abs(M),coseno3);
	}
  return suma;
}
/**
   Reads paprameter file
*/
void ReadParameters(const char *fname,parameters *x)
{
  char aux[500];
  int n,pots;
  ifstream fp;
  fp.open(fname);
  if (!fp) Error("Couldn't open parameter file");
  x->points=0;   // number of points for the representation of functions
  x->lagpoints=0; // number of points of the Lagrange mesh
  x->radius=0;    // radius for the representation of functions (fm)
  x->lag_box=0;   // size of the Lagrange mesh (fm)
  x->theta_points=0;  // number of angular points
  x->width=0;  // energy width 
  x->lmax=0;  // largest partial wave
  x->lmin=0;  // smallest partial wave
  x->ltransfer=0;  // maximum transferred orbital angular momentum 
  x->remnant=1;  // include remnant? 
  x->only_direct=0;  // Perform only direct calculation?
  x->Z_x=0;  // number of protons of cluster x
  x->N_x=0;      // number of neutrons of cluster x
  x->Z_b=0;  // number of protons of cluster b
  x->N_b=0;  // number of neutrons of cluster b
  x->a_binding=0;  // binding energy of cluster x in system a
  x->Z_target=0;   // number of protons of target nucleus
  x->N_target=0;   // number of neutrons of target nucleus
  x->energy_lab=0; // incident energy in lab frame
  x->threshold=0.;  
  x->emin=0; 
  x->emax=0; 
  x->estep=0; 
  x->parity_A=1; // target parity (+1 or -1)
  x->kondel=0; // do not use Koning Delaroche
  x->rpa_formfactor=1;  // RPA formfactor for inelastic scattering
  x->gaussian=1;  // Gaussian proton-nucleon potentials for inelastic scattering
  x->pot_v0=100.; //strength of proton-nucleon potential
  x->sigma=1.;    // range of proton-nucleon potential
  x->alpha=0.7; // isovector factor (scaling factor for the proton-proton/proton-neutron potential)
  x->beta=0.1;  // strength of the collective formfactor 
  x->radial_cutoff=1.e5;
  x->ampli_threshold=0.;
  x->en_threshold=1.e5;
  pots=0;
  while(fp.getline(aux,500))
    {
      ReadParD(aux,"points",&(x->points));
      ReadParD(aux,"theta_points",&(x->theta_points));
      ReadParD(aux,"lagpoints",&(x->lagpoints));
      ReadParD(aux,"lmax",&(x->lmax));
      ReadParD(aux,"lmin",&(x->lmin));
      ReadParD(aux,"ltransfer",&(x->ltransfer));
      ReadParD(aux,"remnant",&(x->remnant));
      ReadParD(aux,"only_direct",&(x->only_direct));
      ReadParD(aux,"num_levels",&(x->num_levels));
      ReadParD(aux,"kondel",&(x->kondel));
      ReadParD(aux,"gaussian",&(x->gaussian));
      ReadParD(aux,"rpa_formfactor",&(x->rpa_formfactor));

      ReadParF(aux,"radius",&(x->radius));
      ReadParF(aux,"lag_box",&(x->lag_box));
      ReadParF(aux,"radius",&(x->radius));
      ReadParF(aux,"Z_x",&(x->Z_x));
      ReadParF(aux,"N_x",&(x->N_x));
      ReadParF(aux,"Z_b",&(x->Z_b));
      ReadParF(aux,"N_b",&(x->N_b));
      ReadParF(aux,"a_binding",&(x->a_binding));
      ReadParF(aux,"Z_target",&(x->Z_target));
      ReadParF(aux,"N_target",&(x->N_target));
      ReadParF(aux,"energy_lab",&(x->energy_lab));
      ReadParF(aux,"emin",&(x->emin));
      ReadParF(aux,"emax",&(x->emax));
      ReadParF(aux,"estep",&(x->estep));
      ReadParF(aux,"width",&(x->width));
      ReadParF(aux,"threshold",&(x->threshold));
      ReadParF(aux,"radial_cutoff",&(x->radial_cutoff));
      ReadParF(aux,"ampli_threshold",&(x->ampli_threshold));
      ReadParF(aux,"en_threshold",&(x->en_threshold));
      ReadParF(aux,"sigma",&(x->sigma));
      ReadParF(aux,"alpha",&(x->alpha));
      ReadParF(aux,"beta",&(x->beta));
      ReadParF(aux,"pot_v0",&(x->pot_v0)); 
      ReadParF(aux,"J_A",&(x->J_A));
      ReadParF(aux,"J_B",&(x->J_B));
      ReadParD(aux,"parity_A",&(x->parity_A));

      ReadParStr(aux,"target_states",x->target_states); 
      ReadParStr(aux,"coupl_pot_type",x->coupl_pot_type);
      ReadParStr(aux,"state_file",x->state_file);
      ReadParStr(aux,"fl_elastic",x->fl_elastic);
      ReadParStr(aux,"fl_ps",x->fl_ps);
      ReadParStr(aux,"fl_output",x->fl_output);
      ReadParStr(aux,"fl_cross_dE",x->fl_cross_dE);
      ReadParStr(aux,"fl_cross_dEdL",x->fl_cross_dEdL);
      ReadParStr(aux,"fl_cross_direct",x->fl_cross_direct);
      ReadParStr(aux,"fl_source",x->fl_source);
      ReadParStr(aux,"fl_hm",x->fl_hm);
      ReadParStr(aux,"fl_cluster_wf",x->fl_cluster_wf);
      ReadParStr(aux,"fl_cross_direct_dL",x->fl_cross_direct_dL);
      ReadParStr(aux,"fl_cross_eb",x->fl_cross_eb);
      ReadParStr(aux,"fl_cross_eb_dL",x->fl_cross_eb_dL);
      ReadParStr(aux,"fl_cross_total",x->fl_cross_total);
      ReadParStr(aux,"fl_spwf",x->fl_spwf);
      ReadParStr(aux,"fl_phonon",x->fl_phonon);
    }
  fp.clear();
  fp.seekg(0, std::ios_base::beg );
  while(fp.getline(aux,500))
    {
      if (!pots) pots=ReadPotentials(aux,"Potentials-Start",x->potentials,&fp,
                                     x->points,x->lagpoints,x->radius);
    }
  // for(n=0;n<2;n++)
  //   {
  //     x->potentials[n].Fill(x->points,x->radius);
  //   }
  fp.close();

}

/**
   Adds Coulomb potential
*/
void optical::AddCoulomb(double q1q2)
{
  int n;
  for(n=0;n<r.size();n++)
    {
      if(r(n)>radcoul)
        {
          Coulomb(n)=E_CUADRADO*q1q2/r(n);
        }
      else
        {
          Coulomb(n)=E_CUADRADO*q1q2*(3.-(r(n)/radcoul)* (r(n)/radcoul))/(2.*radcoul);

        }
      pot(n)+=Coulomb(n);
    }
  for(n=0;n<r_reduced.size();n++)
    {
      if(r_reduced(n)>radcoul)
        {
          pot_reduced(n)+=E_CUADRADO*q1q2/r_reduced(n);
        }
      else
        {
          pot_reduced(n)+=E_CUADRADO*q1q2*(3.-(r_reduced(n)/radcoul)* (r_reduced(n)/radcoul))/(2.*radcoul);
        }
    }
}
complex<double>  Tmatrix(state *f, state *g, state *u, nlpotential *d_optical,nlpotential *vpn,nlpotential *vnn, 
int l,lagrange* lag,lagrange* lag_theta,int li,int lf,int K)
{
	int n0, n1, n2, m, lp, ld,index;
	double rAp, theta, rBb, rdx, rdz, rbnx, rbnz, rbn, sine, cosine, coseno_d,
		km,rAn,rBp,rBpx,rBpz,delta,rBn,rnpp,rdpp,rdpn,rAax,rAaz,rAa,rbA,rbAx,rbAz;
	complex<double>  fl, gl, ud,udp,opt_d, coupling, corepot, inpot, remnant, vpni, sum,vnni;
	ld = f->l; // orbital angular momentum of indident partial wave
	lp = g->l;   // orbital angular momentum of outgoing partial wave
  delta=vpn->r[2]-vpn->r[1];
  sum=0.; 
  for(n0=0;n0<lag->N;n0++)
  {
    rBb=lag->xr[n0]; // coordinate between final deuteron and outgoing neutron
    for (n1 = 0; n1 <lag->N; n1++)
    {
      rAn = lag->xr[n1]; // coordinate between target neutron and proton
      for (n2 = 0; n2 < lag_theta->N; n2++)
      {
        theta = lag_theta->xr[n2];
        sine = sin(theta);
        cosine = cos(theta);
        rbnx = 0.5 * (rAn * sine);
        rbnz = 0.5 * rAn * cosine -rBb;
        rbn = sqrt(rbnx * rbnx + rbnz * rbnz); // intrinsic coordinate of initial deuteron
        rAax = (3./4.)*rAn * sine;
        rAaz = 0.5*rBb +(3./4.)* rAn * cosine;
        rAa = sqrt(rAax * rAax + rAaz * rAaz);  // coordinate between incident deuteron and target neutron 
        rbAx = 0.5*rAn * sine;
        rbAz = 0.5*rAn * cosine;
        rbA = sqrt(rbAx * rbAx + rbAz * rbAz);  // coordinate between the two neutrons
        coseno_d = rbnz / rbn;
        index=int(rBb/delta)-1;
        if (index>=g->wf.size()) index=g->wf.size()-1;
        gl=g->wf(index);  // outgoing partial wave

        index=int(rAa/delta)-1;
        if (index>=g->wf.size()) index=g->wf.size()-1;
        fl=f->wf(index);  // incoming partial wave 

        index=int(rbn/delta)-1;
        if (index>=g->wf.size()) index=g->wf.size()-1;
        ud=u->wf(index); // initial deuteron wavefunction

        index=int(rAn/delta)-1;
        if (index>=g->wf.size()) index=g->wf.size()-1;
        udp=u->wf(index); // final deuteron wavefunction
        vpni=vpn->pot(index); // proton-neutron interaction

        index=int(rbA/delta)-1;
        if (index>=g->wf.size()) index=g->wf.size()-1;
        vnni=vnn->pot(index); // neutron-neutron interaction

        index=int(rAa/delta)-1;
        if (index>=g->wf.size()) index=g->wf.size()-1;
        opt_d=d_optical->pot(index); // deuteron optical potential

        coupling = AngularCoupling_2(lp,ld,lf,li,K,cosine,coseno_d,rAaz/rAa);
        sum += rAn*rAn * rBb* sine * fl * gl * ud *udp* (vpni+vnni-opt_d)* coupling *lag->w[n0]*
            lag->w[n1]*lag_theta->w[n2]/ (rAa);
      }
    }
  }
  return sum*lag->a*lag->a*lag_theta->a/8.;
}
void TalysInput(double *lmenos, double *lmas, double energy, parameters *parm, ofstream *fp, ofstream *fp2, ofstream *fp3, double s, int parity)
{
	int l;
	double Ex, factor, J, Jp, j_menos, j_mas, norma;
	double *parity1 = new double[parm->ltransfer + int(ceil(s)) + 2];
	double *parity2 = new double[parm->ltransfer + int(ceil(s)) + 2];
	Ex = energy - parm->threshold;
	*fp3 << "NEnergy= " << Ex << "   Entries " << parm->ltransfer + int(ceil(s)) + 2 << endl;
	for (l = 0; l < parm->ltransfer + int(ceil(s)) + 2; l++)
	{
		parity1[l] = 0.;
		parity2[l] = 0.;
	}
	for (l = 1; l < parm->ltransfer; l += 2)
	{
		j_menos = l - 0.5;
		if (l == 0)
			j_menos = 0.5;
		for (Jp = abs(j_menos - s); Jp <= (j_menos + s); Jp++)
		{
			factor = (2. * Jp + 1.) / ((j_menos + s) * (j_menos + s + 2.) - (abs(j_menos - s) - 1.) * (abs(j_menos - s) + 1.));
			parity1[int(Jp)] += factor * lmenos[l];
		}
		j_mas = l + 0.5;
		for (Jp = abs(j_mas - s); Jp <= (j_mas + s); Jp++)
		{
			factor = (2. * Jp + 1.) / ((j_mas + s) * (j_mas + s + 2.) - (abs(j_mas - s) - 1.) * (abs(j_mas - s) + 1.));
			parity1[int(Jp)] += factor * lmas[l];
		}
	}
	for (l = 0; l < parm->ltransfer; l += 2)
	{
		j_menos = l - 0.5;
		if (l == 0)
			j_menos = 0.5;
		for (Jp = abs(j_menos - s); Jp <= (j_menos + s); Jp++)
		{
			factor = (2. * Jp + 1.) / ((j_menos + s) * (j_menos + s + 2.) - (abs(j_menos - s) - 1.) * (abs(j_menos - s) + 1.));
			parity2[int(Jp)] += factor * lmenos[l];
		}
		j_mas = l + 0.5;
		for (Jp = abs(j_mas - s); Jp <= (j_mas + s); Jp++)
		{
			factor = (2. * Jp + 1.) / ((j_mas + s) * (j_mas + s + 2.) - (abs(j_mas - s) - 1.) * (abs(j_mas - s) + 1.));
			parity2[int(Jp)] += factor * lmas[l];
		}
	}
	norma = 0.;
	*fp << Ex << "  ";
	for (Jp = 0; Jp < parm->ltransfer + int(ceil(s)) + 2; Jp++)
	{
		*fp << parity1[int(Jp)] << "    ";
		norma += parity1[int(Jp)] + parity2[int(Jp)];
	}
	*fp << endl;
	*fp2 << Ex << "  ";
	for (Jp = 0; Jp < parm->ltransfer + int(ceil(s)) + 2; Jp++)
	{
		*fp2 << parity2[int(Jp)] << "    ";
	}
	*fp2 << endl;
	for (Jp = 0; Jp < parm->ltransfer + int(ceil(s)) + 2; Jp++)
	{
		if (parity > 0)
		{
			fp3->unsetf(ios_base::floatfield);
			*fp3 << left << setw(5) << Jp;
			*fp3 << std::fixed;
			fp3->precision(7);
			*fp3 << setw(12) << left << parity2[int(Jp)] / norma << left << setw(12) << parity1[int(Jp)] / norma << endl;
		}
		if (parity < 0)
			*fp3 << left << setw(5) << Jp << setw(12) << left << parity1[int(Jp)] / norma << left << setw(12) << parity2[int(Jp)] / norma << endl;
	}
}
///////////////////////////////////////////////////////////////////
/// Initial spin-parity distribution from GFT T-coefficients,
/// in YAHFC input.pop format (projectile -1 0 input.pop).
/// t_menos[l] = T_{l,j=l-1/2},  t_mas[l] = T_{l,j=l+1/2}.
/// parity = target parity (+1 or -1).
///////////////////////////////////////////////////////////////////
void YahfcInput(double *t_menos, double *t_mas, double energy, parameters *parm, ofstream *fp, double s, int parity)
{
  int l;
  double Ex, factor, Jp, j_menos, j_mas, small;
  int NJ = parm->ltransfer + int(ceil(s)) + 2;
  double *parity1 = new double[NJ];   // compound parity = parity_target * (-1)^(odd l)
  double *parity2 = new double[NJ];   // compound parity = parity_target * (-1)^(even l)
  Ex = energy - parm->threshold;
  small = 0.5;
  if (floor(s + 0.5) == s + 0.5) small = 0.;
  for (l = 0; l < NJ; l++) { parity1[l] = 0.; parity2[l] = 0.; }
  // odd l: compound parity = parity * (-1)^l = -parity
  for (l = 1; l < parm->ltransfer; l += 2)
  {
    j_menos = l - 0.5;
    if (l == 0) j_menos = 0.5;
    for (Jp = abs(j_menos - s); Jp <= (j_menos + s); Jp++)
    {
      factor = (2.*Jp+1.) / ((j_menos+s)*(j_menos+s+2.) - (abs(j_menos-s)-1.)*(abs(j_menos-s)+1.));
      parity1[int(Jp)] += factor * t_menos[l];
    }
    j_mas = l + 0.5;
    for (Jp = abs(j_mas - s); Jp <= (j_mas + s); Jp++)
    {
      factor = (2.*Jp+1.) / ((j_mas+s)*(j_mas+s+2.) - (abs(j_mas-s)-1.)*(abs(j_mas-s)+1.));
      parity1[int(Jp)] += factor * t_mas[l];
    }
  }
  // even l: compound parity = parity * (-1)^l = +parity
  for (l = 0; l < parm->ltransfer; l += 2)
  {
    j_menos = l - 0.5;
    if (l == 0) j_menos = 0.5;
    for (Jp = abs(j_menos - s); Jp <= (j_menos + s); Jp++)
    {
      factor = (2.*Jp+1.) / ((j_menos+s)*(j_menos+s+2.) - (abs(j_menos-s)-1.)*(abs(j_menos-s)+1.));
      parity2[int(Jp)] += factor * t_menos[l];
    }
    j_mas = l + 0.5;
    for (Jp = abs(j_mas - s); Jp <= (j_mas + s); Jp++)
    {
      factor = (2.*Jp+1.) / ((j_mas+s)*(j_mas+s+2.) - (abs(j_mas-s)-1.)*(abs(j_mas-s)+1.));
      parity2[int(Jp)] += factor * t_mas[l];
    }
  }
  // Write in YAHFC input.pop format: "Ex  0.0  1", then "2*NJ", then J parity pop lines
  *fp << Ex << "  " << 0.0 << "  " << 1 << endl;
  *fp << 2 * NJ << endl;
  for (Jp = 0; Jp < NJ; Jp++)
  {
    if (parity > 0)
    {
      *fp << Jp+small << "  " <<  1 << "  " << parity2[int(Jp)] << endl;
      *fp << Jp+small << "  " << -1 << "  " << parity1[int(Jp)] << endl;
    }
    if (parity < 0)
    {
      *fp << Jp+small << "  " <<  1 << "  " << parity1[int(Jp)] << endl;
      *fp << Jp+small << "  " << -1 << "  " << parity2[int(Jp)] << endl;
    }
  }
  delete[] parity1;
  delete[] parity2;
}
/***************************************************************************
 * Generate coefficients 9j ((j1 j2)j12 (j3 j4)j34 | (j1 j3)j13 (j2 j4)j24)j
 **************************************************************************/
double Wigner9j(float j1,float j2,float j12,float j3,float j4,float j34,float j13,float j24,float j)
{
  double cg1,cg2;
  // if (j1<70 && j2<70 && j3<70 && j4<70)
    // {
      cg1=sqrt((2.*j12+1.)*(2.*j34+1.)*(2.*j13+1.)*(2.*j24+1.))*
        gsl_sf_coupling_9j(int(2.*j1),int(2.*j2),int(2.*j12),int(2.*j3),int(2.*j4),int(2.*j34),int(2.*j13),int(2.*j24),int(2.*j));
    // }
  // else
  //   {
  //     cg1=sqrt((2.*j12+1.)*(2.*j34+1.)*(2.*j13+1.)*(2.*j24+1.))*wig9j(j1,j2,j12,j3,j4,j34,j13,j24,j);
  //   }
  return cg1;
}
void GetDerivative(optical *vi,optical *vf)
{
  int n;
  double r,f,norm,R0;
  norm=1.;
  if (vi->Aprojectile < 5) 
  {
    R0=vi->radV*pow(vi->Atarget,0.333333333333);
  }
  if (vi->Atarget < 5)
  {
    R0=vi->radV*pow(vi->Aprojectile,0.333333333333);
  } 
  if ((vi->Atarget > 4) && (vi->Aprojectile > 4)) 
  {
    R0=vi->radV*(pow(vi->Aprojectile,0.333333333333)+pow(vi->Atarget,0.333333333333));
  }
  for(n=0;n<vi->pot_reduced.size();n++)
  {
    r=vi->r_reduced[n];
    f=exp((r-R0)/vi->aV); 
    vf->r_reduced[n]=r;
    vf->pot_reduced[n]=-norm*R0*(vi->V*R0/vi->aV)*f/((1.+f)*(1.+f));
  }
}
void Broadening(const vector<state>& f,const vector<state>& g, const state& u,int lk,lagrange* lag,lagrange* lag_theta,parameters *parm)
{
  if (f.empty() || g.empty()) return;
  double krange=0.2;
  double sum,k,rd,rdx,rdz,rpn,rpnx,rpnz,seno,coseno,theta
    ,coseno_d,rBpx,rBpz,rAp,rAn,angular_coupling,
    kstep,kp,kd,delta,energy;
  int n0,n1,n2,index,size,n3,lmax,l,kpoints;
  ofstream fp1;
  fp1.open("broadening.dat");
  complejo fl,ud;
  kstep=0.005;
  kpoints=int(krange/kstep);
  lmax=5;  
  if (f.size() < static_cast<size_t>(lmax)) lmax = f.size();
  if (g.size() < static_cast<size_t>(lmax)) lmax = g.size();
  cx_mat bf = zeros<cx_mat>(lmax,kpoints);
  cx_vec bff = zeros<cx_vec>(kpoints);
  kp=sqrt(2.*AMU*f[0].energy)/HC;
  kd=sqrt(4.*AMU*g[0].energy)/HC;
  delta=f[0].r[2]-f[0].r[1];
  size = u.wf.n_elem;
  for(n0=0;n0<lag->N;n0++)
  {
    sum = 0.;
    rAn = lag->xr[n0];
    for (n1 = 0; n1 <lag->N; n1++)
    {
      rAp = lag->xr[n1];
      for (n2 = 0; n2 < lag_theta->N; n2++)
      {
        theta = lag_theta->xr[n2];
        seno = sin(theta);
        coseno = cos(theta);
        rdx = 0.5 * (rAp * seno);
        rdz = 0.5 * (rAp * coseno + rAn);
        rd = sqrt(rdx * rdx + rdz * rdz);
        rpnx = -rAp * seno;
        rpnz = rAn - rAp * coseno;
        rpn = sqrt(rpnx * rpnx + rpnz * rpnz);
        if (rd < 1.e-12) continue;
        coseno_d = rdz / rd;
        index=int(rpn/delta)-1;
        if (index>=size) index=size-1;
        if (index<=0) index=0;
        ud=u.wf(index);
        // misc1<<rd<<"  "<<rpn<<"  "<<coseno_d<<"  "<<abs(ud)<<endl;
        for(l=0;l<lmax;l++)
        {
          // angular_coupling = gsl_sf_legendre_sphPlm(l,0,coseno_d)*gsl_sf_legendre_sphPlm(l,0,coseno);
          // l=0;
          angular_coupling=1.;
          index=int(rd/delta)-1;
          if (index>=size) index=size-1; 
          if (index<=0) index=0;
          fl=f[l].wf(index);
          for(n3=0;n3<kpoints;n3++)
          {
            k=kstep*(n3+1);
            bf(l,n3) += (1./(k*kd*kp))*rAn*rAp * seno * fl * conj(g[l].wf_reduced(n1))* ud *sin(-k*rAn)* angular_coupling *lag->a*lag_theta->a
            *lag->a*lag->w[n0]*lag->w[n1]*lag_theta->w[n2]/(8.*rd);
          }
        }
      }
    }
  }

  for(l=0;l<lmax;l++)
  {
    for(n3=0;n3<kpoints;n3++)
    {
      bff(n3) += bf(l,n3);
    }
  }
  for(n3=0;n3<kpoints;n3++)
  {
    k=kstep*(n3+1);
    energy=pow(k*HC,2.)/(2.*AMU);
    fp1<<k<<"  "<<energy<<"  "<<real(bff(n3))<<"  "<<imag(bff(n3))<<"   "<<abs(bff(n3))<<endl;
  }
  // exit(0);
}
