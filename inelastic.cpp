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
/*
Implementation of inelastic scattering exciting RPA/QRPA states
*/
void  inelastic(parameters *parm)
{
    ofstream fp_pot;
    fp_pot.open("pN_interaction.txt");
    ofstream fp_form;
    fp_form.open("formfactor.txt");
    ofstream fp_opt;
    fp_opt.open("optical_pot.txt");
    double hbarx,phc,A_target,ECM,mu_p,kp,eta_p,kpp,eta_pp,dbe1,Rf,Rt
    ,A_projectile,Z_projectile,Ef;
    int l;
    cx_vec c= zeros<cx_vec>(parm->lagpoints);
    cx_vec ps= zeros<cx_vec>(parm->lmax);
    cx_vec exp_delta_coulomb_p= zeros<cx_vec>(parm->lmax);
    cx_vec exp_delta_coulomb_pp= zeros<cx_vec>(parm->lmax);
    cx_vec tmatrix= zeros<cx_vec>(parm->lmax);
    cx_mat tmatrix_angular = zeros<cx_mat>(parm->lmax+1,parm->lmax+1);  // tmatrix for angle-differential cross sections
    lagrange lag(parm->points,parm->lagpoints,parm->lag_box);
    lagrange lag_theta(parm->theta_points,20,PI);
    lag.LagrangeBasis();
    lag_theta.LagrangeBasis();
    cx_vec ff = zeros<cx_vec>(parm->lagpoints);  // this is the formfactor
    optical *Up=new optical(parm->points,parm->radius,parm->lagpoints); // proton optical potential
    nlpotential *vpn=new nlpotential(parm->points,parm->radius,parm->lagpoints); // proton-neutron interaction
    nlpotential *vpp=new nlpotential(parm->points,parm->radius,parm->lagpoints); // proton-proton interaction
    phonon* peak=new phonon(parm->fl_phonon,parm->radius,parm->points,parm,&lag);  // reads RPA/QRPA state from file
    vector <state> chi_p(parm->lmax,state(parm->points,&lag));  // incoming proton distorted waves
    vector <state> chi_pp(parm->lmax,state(parm->points,&lag)); // outgoing proton distorted waves
    hbarx=HC*HC/(2.*AMU);
    phc=AMU/(8.*PI*PI*PI*HC*HC);
    A_target=parm->Z_target+parm->N_target;
    A_projectile=parm->Z_b+parm->N_b;
    Z_projectile=parm->Z_b;
    ECM = (A_target* parm->energy_lab / (1. + A_target));
    mu_p=A_target/(1.+A_target);
    kp=sqrt(mu_p*ECM/hbarx);
    eta_p=parm->Z_target*mu_p*E2HC*AMU/(HC*kp);
    Ef=ECM-peak->energy;
    // Ef=ECM-4.43;
    kpp=sqrt(mu_p*(Ef)/hbarx);
    eta_pp=parm->Z_target*mu_p*E2HC*AMU/(HC*kpp);
    ProtonNucleonPotential(vpn,vpp,parm->pot_v0,parm->sigma,&lag,parm);
    Write(vpn->r,vpn->pot,&fp_pot);
    parm->potentials[0].Aprojectile=A_projectile;
    parm->potentials[0].Atarget=A_target;
    parm->potentials[0].Fill(&lag);
    parm->potentials[0].Fill(parm->points,parm->radius);
    cout<<"charge: "<<parm->Z_target*Z_projectile<<endl;
    parm->potentials[0].AddCoulomb(parm->Z_target*Z_projectile); 
    Up->type="loc";
    Up=&parm->potentials[0];
    Write(Up->r_reduced,Up->pot_reduced,&fp_opt);
    cout<<"****************************************************************"<<endl;
    cout<<"  Inelastic scattering of a projectile with "<<parm->Z_b<<" protons and "<<parm->N_b
    <<" neutrons on a target with "<<A_target<<" nucleons"<<endl;
    cout<<"  Excitation of the state with energy "<<peak->energy<<" MeV"<<endl;
    cout<<"  Lab energy:  "<<parm->energy_lab<<"  CM energy:  "<<ECM<<endl;
     cout<<"  Final energy:  "<<parm->energy_lab<<"  CM energy:  "<<ECM<<endl;
    cout<<"  Initial momentum: "<<kp<<" fm-1"<<"  Final momentum: "<<kpp<<" fm-1"<<endl;
    InitializeDistortedWaves(chi_p,chi_pp,mu_p,ECM,Ef,Up,parm,&lag,ps,exp_delta_coulomb_p,exp_delta_coulomb_pp);
    // Write(chi_p[0].r_reduced,chi_p[0].wf_reduced,&misc2); 
    if(parm->rpa_formfactor) formfactor(peak,parm,vpn,vpp,ff,&lag,&lag_theta);
    else formfactor(Up,ff,parm->beta,parm);
    Write(lag.xr,ff,&fp_form);
    // dbe1=dBE1dE(peak,&lag);
    // cout<<"BE1: "<<dbe1<<" e^2 fm^2"<<endl;
    // InelasticTmatrix(tmatrix,ff,chi_p,chi_pp,&lag,exp_delta_coulomb_p,exp_delta_coulomb_pp,kp,kpp);
    InelasticTmatrixAngular(tmatrix_angular,ff,chi_p,chi_pp,&lag,exp_delta_coulomb_p,exp_delta_coulomb_pp,kp,kpp);
    // CrossSection(tmatrix,kp,kpp,mu_p);
    CrossSectionAngular(tmatrix_angular,kp,kpp,mu_p,parm,ps);
}

/*
Calculation of the RPA dipole formfactor, Eq. (30) in the notes  ''proton inelastic scattering''
*/
void formfactor(phonon* peak,parameters *parm,nlpotential *vpn,nlpotential *vpp,cx_vec &f,lagrange* lag,lagrange* lag_theta)
{
    int n,m,n1,n2,index,particle,hole,li,lk,maxtransitions;
    double rp,r,seno,theta,r_pnx,r_pnz,r_pn,delta,xy
    ,racah_factor,ji,jk;
    complejo sum=0.;
    complejo potential;
    f.zeros();
    delta=vpn->r[5]-vpn->r[4];
    maxtransitions=peak->n_transitions;
    for (n=0;n<maxtransitions;n++)
    {
        particle=peak->particle[n]-1;
        hole=peak->hole[n]-1;
        li=peak->st[particle].l;
        lk=peak->st[hole].l;
        ji=peak->st[particle].j;
        jk=peak->st[hole].j;
        xy=peak->X[n]+peak->Y[n];
        racah_factor=(4./3.)*PI*PI*Wigner9j(li,0.5,ji,lk,0.5,jk,1,0,1)*ClebsGordan(li,0,lk,0,1,0)*sqrt(2.*(2.*li+1.)*(2*lk+1.));
        cout<<" Transition number "<<n<<"  lh: "<<li<<"   jh: "<<ji<<
        "   Nh: "<<hole+1<<"   Eh: "<<peak->st[hole].energy<<"   isospin: "<<peak->st[hole].isospin/4.<<"  lp: "<<lk<<"   jp: "<<jk<<
        "   Np: "<<particle+1<<"   Ep: "<<peak->st[particle].energy<<"   isospin: "<<peak->st[particle].isospin/4.<<"   X: "<<peak->X[n]<<"   Y: "<<peak->Y[n]<<endl;
        // for(n1=0;n1<lag->N;n1++)
        // {
        //     r=lag->xr[n1];
        //     misc1<<r<<" "<<real(peak->st[particle].wf_reduced[n1])<<" "<<imag(peak->st[particle].wf_reduced[n1])<<endl;
        //     misc3<<r<<" "<<real(peak->st[hole].wf_reduced[n1])<<" "<<imag(peak->st[hole].wf_reduced[n1])<<endl;
        // }
        // for(n1=0;n1<parm->points;n1++)
        // {
        //     r=v->r[n1];
        //     misc2<<r<<"  "<<real(peak->st[particle].wf[n1])<<" "<<imag(peak->st[particle].wf[n1])<<endl;
        //     misc4<<r<<"  "<<real(peak->st[hole].wf[n1])<<" "<<imag(peak->st[hole].wf[n1])<<endl;
        //     misc6<<r<<"  "<<real(v->pot[n1])<<endl;
        // }
        // exit(0);
        // cout<<"Size: "<<v->r.size()<<endl;
        for (m=0;m<lag->N;m++)
        {
            rp=lag->xr[m];
            f(m)=0.;
            for(n1=0;n1<lag->N;n1++)
            {
                r=lag->xr[n1];
                for(n2=0;n2<lag_theta->N;n2++)
                {
                    theta = lag_theta->xr[n2];
                    r_pnx=rp*cos(theta);
                    r_pnz=r-rp*sin(theta);
                    r_pn=sqrt(rp*rp+r*r-2.*rp*r*cos(theta));
                    index=int(r_pn/delta)-1;
                    if (index>=vpn->r.size()) index=vpn->r.size()-1;
                    if(peak->st[particle].isospin<0) potential=vpn->pot[index];
                    if(peak->st[particle].isospin>0) potential=vpp->pot[index];
                    // misc2<<r_pn<<"  "<<real(potential)<<"  "<<imag(potential)<<"\n";
                    f(m)+=xy*racah_factor*peak->st[particle].wf_reduced[n1]*peak->st[hole].wf_reduced[n1]*potential*cos(theta)*sin(theta)*r*r*lag->w[n1]*lag_theta->w[n2]*lag->a*lag_theta->a/4.;
                }
            }
        }
    }
}


/*
Calculation of the collective dipole formfactor
*/
void formfactor(optical *Up,cx_vec &f,double beta,parameters* parm)
{
    optical dUdr(parm->points,parm->radius,parm->lagpoints);
    GetDerivative(Up,&dUdr);
    f=beta*Up->radV*dUdr.pot_reduced;
    cout<<"Formfactor: "<<beta<<"  "<<Up->radV<<endl;
}

/*
Calculation of the RPA dipole response
*/
double dBE1dE(phonon* peak,lagrange* lag)
{
    ofstream fp_trandens_p;
    fp_trandens_p.open("tran_dens_p.txt");
    ofstream fp_trandens_n;
    fp_trandens_n.open("tran_dens_n.txt");
    int n1,particle,hole,li,lk,maxtransitions,n,ltemp,count_n,count_p;
    double r,xy,ji,jk,jtemp,threshold,qeff_n,qeff_p;
    double racah_factor;
    // complejo racah_factor;
    cx_vec trandens_p= zeros<cx_vec>(lag->N);
    cx_vec trandens_n= zeros<cx_vec>(lag->N);
    complejo sum=0.;
    maxtransitions=peak->n_transitions; 
    count_n=0;
    count_p=0;
    threshold=0.;
    // qeff_n=-3./11;  
    qeff_n=1.;  
    // qeff_p=8./11;
    qeff_p=0.;
    for (n=0;n<maxtransitions;n++) 
    {
        particle=peak->particle[n]-1;
        hole=peak->hole[n]-1;
        li=peak->st[particle].l;
        lk=peak->st[hole].l;
        ji=peak->st[particle].j;
        jk=peak->st[hole].j;
        xy=peak->X[n]+peak->Y[n];
        if(abs(xy)>threshold)
        {   
            if(peak->st[particle].isospin<0) {cout<<" Transition number "<<n<<" is large (neutrons)"<<endl; count_n++;}
            if(peak->st[particle].isospin>0) {cout<<" Transition number "<<n<<" is large (protons)"<<endl; count_p++;}
        } 
        if (particle>hole)
        {
            swap(li,lk);
            swap(ji,jk);
        }
        // racah_factor=(1./sqrt(6.*PI))*Wigner9j(li,0.5,ji,lk,0.5,jk,1,0,1)*ClebsGordan(li,0,lk,0,1,0)*sqrt((2.*li+1.)*(2*lk+1.));
        // racah_factor=real(pow(-1,0.5*(li-lk+1)))*pow(-1,ji+1-jk)*sqrt(((2.*ji+1))/(4.*PI))*ClebsGordan(ji,-0.5,1,0,jk,-0.5)*sqrt(3.);
        // racah_factor=-real(pow(-1,0.5*(li-lk+1)))*sqrt(((2.*ji+1))/(4.*PI))*ClebsGordan(ji,-0.5,1,0,jk,-0.5)*sqrt(3.);
        racah_factor=-real(pow(-1,0.5*(li-lk+1)))*sqrt(((2.*ji+1))/(4.*PI))*ClebsGordan(ji,-0.5,1,0,jk,-0.5);
        cout<<" Transition number "<<n<<"  "<<real(pow(-1,0.5*(li-lk+1)))*pow(-1,ji+1-jk)<<"   "<<sqrt((3*(2.*ji+1))/(4.*PI))<<
        "   "<<ClebsGordan(ji,0.5,1,0,jk,0.5)<<"   racah: "<<racah_factor/sqrt(3.)<<endl;
        // racah_factor=sqrt(3.);
        for(n1=0;n1<lag->N;n1++)
        {
            r=lag->xr[n1];
            if(abs(xy)>threshold)
            {
                if(peak->st[particle].isospin<0) trandens_n[n1]+=xy*racah_factor*peak->st[particle].wf_reduced[n1]*peak->st[hole].wf_reduced[n1];
                if(peak->st[particle].isospin>0) trandens_p[n1]+=xy*racah_factor*peak->st[particle].wf_reduced[n1]*peak->st[hole].wf_reduced[n1];
            } 
        }
    }
    cout<<"Number of neutron transitions: "<<count_n<<endl;
    cout<<"Number of proton transitions: "<<count_p<<endl;
    sum=0.;
    for(n1=0;n1<lag->N;n1++)
    {
        r=lag->xr[n1];
        fp_trandens_p<<r<<"  "<<real(trandens_p[n1])<<endl;
        fp_trandens_n<<r<<"  "<<real(trandens_n[n1])<<endl;
        sum+=(qeff_n*trandens_n[n1]+qeff_p*trandens_p[n1])*r*r*r*
                lag->w[n1]*lag->a/2.;
        cout<<r<<"  "<<real(sum)/qeff_n<<"  "<<real(trandens_n[n1])<<endl;  
    }
    // cout<<"dBe1 : "<<3.*E_CUADRADO*abs(sum)*abs(sum)<<endl;  
    return E_CUADRADO*abs(sum)*abs(sum);
}





/*
Proton-nucleon gaussian interaction
*/
void ProtonNucleonPotential(nlpotential *vpn,nlpotential *vpp,double v0,double sigma,lagrange* lag,parameters* parm)
{
    int n;
    double r,pradius,coulomb;
    pradius=0.85;
    coulomb=1.;
    for(n=0;n<lag->N;n++)
    {
        r=lag->r[n];
        vpn->r_reduced[n]=r;
        vpp->r_reduced[n]=r;
        if (parm->gaussian==1) vpn->pot_reduced[n]=-v0*exp(-r*r/(2.*sigma*sigma));
        if (parm->gaussian==0) vpn->pot_reduced[n]=-v0*exp(-r/sigma)/r;
        vpp->pot_reduced[n]=parm->alpha*vpn->pot_reduced[n];
        if(r>pradius)
        {
          vpp->pot_reduced[n]+=coulomb*E_CUADRADO/r;
        }
        else
        {
          vpp->pot_reduced[n]+=coulomb*E_CUADRADO*(3.-(r/pradius)* (r/pradius))/(2.*pradius);
        }
        // misc2<<r<<"  "<<real(vpn->pot_reduced[n])<<"  "<<exp(-r/sigma)<<"  "<<exp(-r/sigma)/r<<"  "<<sigma<<endl;
    }

    for(n=0;n<vpn->pot.size();n++)
    {
        r=vpn->r[n];
        if (parm->gaussian==1) vpn->pot[n]=-v0*exp(-r*r/(2.*sigma*sigma));
        if (parm->gaussian==0) vpn->pot[n]=-v0*exp(-r/sigma)/r;
        vpp->pot[n]=parm->alpha*vpn->pot[n];
        if(r>pradius)
        {
          vpp->pot[n]+=coulomb*E_CUADRADO/r;
        }
        else
        {
          vpp->pot[n]+=coulomb*E_CUADRADO*(3.-(r/pradius)* (r/pradius))/(2.*pradius);
        }
        //  misc3<<r<<"  "<<real(vpn->pot[n])<<"  "<<exp(-r/sigma)<<"  "<<exp(-r/sigma)/r<<"  "<<sigma<<endl;
    }
}

/*
Calculation of the dipole T-matrix, Eq. (33) in the notes  ''proton inelastic scattering''
*/
void InelasticTmatrix(cx_vec &tmatrix,cx_vec &ff,vector <state> &chi_p,vector <state> &chi_pp,lagrange *lag,
    cx_vec &exp_delta_coulomb_p,cx_vec &exp_delta_coulomb_pp,double kp,double kpp)
{
    int lpp,lmax,n,lp;
    double racah_factor,jp,jpp,clebsch,r;
    complejo phase;
    lmax=chi_p.size();
    tmatrix.zeros();
    for(lpp=0;lpp<lmax;lpp++)
    {
        for(lp=lpp-1;lp<=lpp+1;lp++)
        {
            racah_factor=0.;
            if (lp>-1 && lp<lmax) 
            {
                clebsch=4.*PI*ClebsGordan(lp,0.,lpp,0.,1,0.)*sqrt(2.*(2.*lpp+1.)*(2.*lp+1.))/(kp*kpp);
                phase=exp_delta_coulomb_p[lp]*exp_delta_coulomb_pp[lpp]*pow(I,lp-lpp);
                for(jp=lp-0.5;jp<=lp+0.5;jp++)
                {
                    if(jp<0.) jp=lp+0.5;
                    for(jpp=lpp-0.5;jpp<=lpp+0.5;jpp++)
                    {
                        if(jpp<0.) jpp=lpp+0.5;
                        racah_factor+=Wigner9j(lp,0.5,jp,lpp,0.5,jpp,1.,0,1.);
                    }
                }
                for(n=0;n<lag->N;n++)
                {
                    r=lag->xr[n];
                    if (lp>-1 && lp<lmax) tmatrix[lpp]+=phase*clebsch*racah_factor*chi_p[lp].wf_reduced[n]*chi_pp[lpp].wf_reduced[n]*ff[n]
                    *lag->w[n]*lag->a/2.;
                }
            }
        }
    }
}

/*
Calculation of the dipole T-matrix for angle-differential cross sections, Eq. (32) in the notes  ''proton inelastic scattering''
*/
void InelasticTmatrixAngular(cx_mat &tmatrix,cx_vec &ff,vector <state> &chi_p,vector <state> &chi_pp,lagrange *lag,
    cx_vec &exp_delta_coulomb_p,cx_vec &exp_delta_coulomb_pp,double kp,double kpp)
{
    int lpp,lmax,n,lp;
    double clebsch,r;
    complejo phase;
    lmax=chi_p.size();
    tmatrix.zeros();
    for(lpp=0;lpp<lmax;lpp++)
    {
        for(lp=lpp-1;lp<=lpp+1;lp++)
        {
            if (lp>-1 && lp<lmax) 
            {
                clebsch=4.*PI*ClebsGordan(lp,0.,lpp,0.,1,0.)*(2.*lp+1.)*sqrt((2.*lpp+1.)/3.)/(kp*kpp);
                phase=exp_delta_coulomb_p[lp]*exp_delta_coulomb_pp[lpp]*pow(I,lp-lpp);
                // misc2<<lp<<"  "<<lpp<<"  "<<real(phase)<<"  "<<imag(phase)<<"  "<<real(clebsch)<<"  "<<imag(clebsch)<<endl;
                for(n=0;n<lag->N;n++)
                {
                    r=lag->xr[n];
                    if (lp>-1 && lp<lmax) tmatrix(lp,lpp)+=phase*clebsch*chi_p[lp].wf_reduced[n]*chi_pp[lpp].wf_reduced[n]*ff[n]
                    *lag->w[n]*lag->a/2.;
                    // misc1<<lag->xr[n]<<"  "<<real(tmatrix(lp,lpp))<<"  "<<phase*clebsch<<"  "<<chi_p[lp].wf_reduced[n]
                    // <<"  "<<chi_pp[lpp].wf_reduced[n]<<"  "<<ff[n]<<endl;
                }
            }
        }
    }
    // exit(0);
}


void InitializeDistortedWaves(vector <state> &chi_p,vector <state> &chi_pp,double mu_p,double Ei,double Ef,
   nlpotential* Up,parameters* parm,lagrange* lag,cx_vec &ps,cx_vec &exp_delta_coulomb_p,cx_vec &exp_delta_coulomb_pp)
{
    int l;
    double kp,kpp,eta_p,eta_pp,hbarx;
    cx_vec c;
    complejo ps1;
    hbarx=HC*HC/(2.*AMU);
    kpp=sqrt(mu_p*(Ef)/hbarx);
    kp=sqrt(mu_p*(Ei)/hbarx);
    eta_pp=parm->Z_target*mu_p*E2HC*AMU/(HC*kpp);
    eta_p=parm->Z_target*mu_p*E2HC*AMU/(HC*kp);
    for (l=0;l<parm->lmax;l++)
    {
        chi_p[l].l=l;
        chi_p[l].energy=Ei;
        ps(l)=chi_p[l].GenScatt(mu_p,parm->Z_target,Up,lag,c);
        chi_pp[l].l=l;
        chi_pp[l].energy=Ef;
        ps1=chi_pp[l].GenScatt(mu_p,parm->Z_target,Up,lag,c);
        exp_delta_coulomb_p[l] = exp(I*(deltac(l,eta_p)));
        exp_delta_coulomb_pp[l] = exp(I*(deltac(l,eta_pp)));
    }
}
void CrossSection(cx_vec &tmatrix,double kp,double kpp,double mu)
{
    ofstream fp_tmatrix;
    ofstream fp_xsl;
    fp_tmatrix.open("tmatrix.txt");
    fp_xsl.open("cross_l.txt");
    // open(fp_xsl);
    int l,lmax;
    double cross,mevfm,scale;
    scale=10.;
    mevfm=kpp*mu*mu*AMU*AMU/(8*PI*PI*HC*HC*HC*HC*kp);
    lmax=tmatrix.size();
    cross=0.;
    for(l=0;l<lmax;l++)
    {
        cross+=mevfm*abs(tmatrix[l]*tmatrix[l])*scale;
        fp_tmatrix<<l<<"  "<<real(tmatrix[l])<<"  "<<imag(tmatrix[l])<<"  "<<abs(tmatrix[l])<<endl;
        fp_xsl<<l<<"  "<<cross<<endl;
    }
    cout<<"Cross section: "<<cross<<endl;
}
void CrossSectionAngular(cx_mat &tmatrix,double kp,double kpp,double mup,parameters* parm,cx_vec &ps)
{
    ofstream fp_tmatrix;
    ofstream fp_xsl;
    ofstream fp_cx_elastic;
    ofstream fp_elastic_rutherford;
    fp_elastic_rutherford.open("elastic_rutherford.txt"); 
    fp_cx_elastic.open("elastic_cross.txt");
    fp_tmatrix.open("tmatrix.txt");
    fp_xsl.open("cross_angular.txt");
    int l,lp,n,mu;
    complejo sum;
    vec cross= zeros<vec>(parm->theta_points);
    vec cxr= zeros<vec>(parm->theta_points);
    vec cx= zeros<vec>(parm->theta_points);
    vec theta= zeros<vec>(parm->theta_points);
    double mevfm,scale,theta_step,spherical,q1q2,totalcross
    ,spinfactor;
    theta_step=PI/(parm->theta_points);
    scale=10.;
    spinfactor=(2.*parm->J_B+1.)/(6*(2.*parm->J_B+1.));
    mevfm=kpp*mup*mup*AMU*AMU/(8*PI*PI*HC*HC*HC*HC*kp);
    cout<<"mevfm: "<<mevfm<<endl;
    q1q2=parm->Z_target*parm->Z_b;
    totalcross=0.;  
    for(n=0;n<parm->theta_points;n++)
    {
        theta(n)=n*theta_step;
        for(mu=-1;mu<=1;mu++)
        {
            sum=0.;
            for(lp=0;lp<parm->lmax;lp++)
            {
                if (lp>=abs(mu))
                {
                    spherical=gsl_sf_legendre_sphPlm(lp,abs(mu),cos(theta(n)));
                    for(l=lp-1;(l<=lp+1) && (l<parm->lmax);l++)
                    {
                        if (l>=0)
                        {
                            sum+=tmatrix(l,lp)*ClebsGordan(l,0,lp,mu,1,mu)*spherical;
                        }
                    }
                }
            }
            cross(n)+=spinfactor*mevfm*abs(sum*sum)*scale;
        }
        fp_xsl<<theta(n)*180./PI<<"  "<<cross(n)<<"  "<<endl;
        totalcross+=cross(n)*2.*PI*sin(theta(n))*theta_step; 
    }
    elastic_cross(kp,ps,cx,theta,mup,q1q2,cxr);
    Write(theta,cx,&fp_cx_elastic);
    Write(theta,cxr,&fp_elastic_rutherford);
    for(l=0;l<parm->lmax;l++)
    {
        for(lp=l-1;lp<l+2;lp++)
        {
            if (lp>0 && lp<parm->lmax) fp_tmatrix<<l<<"  "<<lp<<"  "<<real(tmatrix(l,lp))<<"  "<<imag(tmatrix(l,lp))<<"  "<<abs(tmatrix(l,lp))<<endl;
        }
    }
    cout<<"Angle-integrated Cross section: "<<totalcross<<" mb"<<endl;
}





double Rfunction(float mp,float lp,float mlambda,float l)
{
    double R;
    float j,jp;
    R=0.;
    for (j=l-0.5;j<=l+0.5;j++)
    {
        if(j<0.) j=l+0.5;
        for (jp=lp-0.5;jp<=lp+0.5;jp++)
        {
            if(jp<0.) jp=lp+0.5;
            R+=ClebsGordan(0.5,mp,lp,mlambda,jp,mp+mlambda)*ClebsGordan(0.5,mp,l,0.,j,mp);
            cout<<0.5<<"  "<<mp<<"  "<<lp<<"  "<<mlambda<<jp<<"  "<<mp+mlambda<<" Clebsh: "<<ClebsGordan(0.5,mp,lp,mlambda,jp,mp+mlambda)<<endl;
            cout<<0.5<<"  "<<mp<<"  "<<l<<"  "<<0<<j<<"  "<<mp<<" Clebsh: "<<ClebsGordan(0.5,mp,l,0.,j,mp)<<endl;
        }
    }
    return R;
}
