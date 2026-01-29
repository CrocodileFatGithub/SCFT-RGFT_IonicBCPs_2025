/**********************************************************************/
/************************* length unit b0 *****************************/

#include<stdio.h>
#include<stdlib.h>
#include<math.h>
#include<time.h>

//#include</Applications/fftw/fftw-3.3.10/api/fftw3.h>


#include <fftw3.h>
#include <gsl/gsl_blas.h>
#include <gsl/gsl_linalg.h>



#define Pi 3.141592653589
#define Pi_sqrt pow(Pi,0.5)
#define Pi_2 Pi*2.0
#define Pi_4 Pi*4.0


double freeE(double *wA,double *wB, double *phA,double *phB,double *eta);

double getConc_DiscreteGaussian(double *phlA,double *phlB,double *wA,double *wB,double *eta);

void sovChain_DiscreteGaussian_CosineFFT(double **g,double *g_in,double **w,int ns,int sign);


//void solve_eq_ADI();
//void solve_eq_ADI_linearized();


void solve_PB_linearized_CosineFFT(double *eta);
void solve_nabla_terms();


void solve_eq_tridiag(int n,double *in,double *out,double **aij);        //  Reflection BC at left end; natural BC at right end //
void solve_eq_tridiag_1st(int n,double *in,double *out,double **aij);    //  Reflection BC at both ends //
void solve_eq_tridiag_2nd(int n,double *in,double *out,double **aij);    //  Natural BC at both ends //

void write_ph(double *phA,double *phB);
void write_W(double *wA,double *wB,double *eta);
void write_elec();

void function_Erf();
void function_Gauss();



void getSelfenergy();
void get_u_Short();

void get_u_Long_3D();
void get_u_Long_2D();
void get_u_Long_1D();


void get_Free_elec_correl();

void solve_Green(int n,double *gA,double *gB,double gC,double gD,int gj);
void solve_Green_ADI(int nx,int ny,int nz,double *f_in,double *f_out,double *kappa_term,double *eps_term);



void Simpson_integral(int n,double h_simp,double *y_simp);
void Simpson_integral_diff_h(int n,double *h_simp,double *y_simp);


void parabolic_extrapolation(double x1,double x2,double x3,double y1,double y2,double y3,double x);





int MaxIT;  //Maximum iteration steps


int Nx,Ny,Nz;
int NxNyNz;

double lx,ly,lz;
double dx,dy,dz;
double dxdy,dxdz;
double dxyz;

double dx_sq;




double A_r;
double err_max_InComp,err_max_FreeE,wopt,wcmp;

double Q_P,Q_ctr,Q_plus,Q_minus;


//double *wA,*wB,*eta,*phA,*phB;

double dens_graft;
double xAB;


int NA,NB;
double fA;
int Nm,NA_half;
double p0,b0,v0;
double b0_sq;
int Ns0;
double ds0;


double *rx,*ry,*rz;
double *rx_sq;


double rsqt;
double integ_cons;

int iter;



/// electric ///
double Z_minus,Z_plus;
double *pot_elec,*rho_elec;
double *rho_elec_plus,*rho_elec_minus,*rho_elec_polym;
double *field_elec_sq,*field_elec_eps;
double *eps_prof,*eps_r_prof;
double fugac_plus,fugac_minus;
double c0_plus,c0_minus;
double c0_scale;
double eps_0,eps_r_A,eps_r_B,eps_A,eps_B;

double delt_AB_v0;

double L_Deby_S,L_Bjer_S;
double multip_Deby,multip_Deby_y;

double Length,Temp,Charge,kbT;  // SI unit //




// Self energy //

double a_plus,a_minus;
double v_plus,v_minus;
double v_plus_ratio,v_minus_ratio;
double u1_plus,u1_minus;
double u2_plus,u2_minus;
double *u_plus,*u_minus;

double u_scale;

int SelfEnergy_type;


double kappa_bulk,kappa_sq_bulk;
double *kappa,*kappa_sq;  // inverse local Debye length //
double a_kap_Pi;  // a*kappa/Pi_sqrt //

int N_Erf;
double *x_Erf,*y_Erf,*y_Erfc;
int i_Erf;
double dx_Erf;

double wopt_u;
//////////////////


double wopt_PB,Sm_PB,err_PB;
int MaxIT_PB;

double wopt_ADI,Sm_ADI;
int MaxIT_ADI;
///////////////


double tt_mask;
//////////////////////////////



//////////////////////
	double freeEnergy,freeOld;
	double freeW,freeU,freeS,free_elec,freeDiff;
	double free_elec_polym,free_elec_laplace,free_elec_ion;
	double free_eta;
	double free_elec_correl,free_elec_correl_S,free_elec_correl_L;


double phB_bulk,eta_bulk;

int PB_step;

double e1,e2,e3,e4,e5,e6,e7,e8,e9,e10,e11,e12;





/////// Green's function ////////
int G_Nk;  // discretization number in k-space //
double G_k_max;  // cutoff in k-space // 
double G_dk_log;
double *G_dk,*G_k;
double G_out;
double *u_plus_S,*u_minus_S;
double *u_plus_L,*u_minus_L;

double gk,gk_sq;

double *G_diff_k,*G_diff_k_exact;

double G_diff_k_sum;

int SelfEnergy_long;


	////// 3D /////
	double **f_Green,**f_Green0;
	int MaxIT_Green_ADI;

	double R_Green;
	int Nx_Green_half,Ny_Green_half,Nz_Green_half;
	int Nx_Green,Ny_Green,Nz_Green;
	int NxNyNz_Green;

	int Nx2,Ny2,Nz2;

	int Step_u_L;

	int Step_elec_correl;
	///////////////


int Dim_Morphology;

double y_para_extrap;
/////////////////////////////////





/////// Gaussian func ////////
int N_Gauss;
double *x_Gauss,*y_Gauss;
int i_Gauss;
double dx_Gauss;

double Gauss_prefactor_3D;
//////////////////////////////


double func_out_Simpson;


///// self-energy for polymer /////
double Z_polym;
double a_polym;
double *u_polym,*u_polym_S,*u_polym_L;
double **wA_tot,**wB_tot;
///////////////////////////////////



//////////// partially charged polymer ///////////
int NA_chg;
int NA_chg_check;
int step_chg,step_chg_half;
double f_chg;

int *chg_index;
double *phA_chg;
//////////////////////////////////////////////////




//////////// with counterion ///////////
int N_ctr;
double Z_ctr;
double a_ctr,v_ctr,v_ctr_ratio;
double *u_ctr,*u_ctr_S,*u_ctr_L;
double u2_ctr;
double *rho_elec_ctr;
////////////////////////////////////////


double u_plus_ref,u_minus_ref,u_polym_ref,u_ctr_ref;  // to rescale self energy input //

double Z_plus_sq,Z_minus_sq,Z_polym_sq,Z_ctr_sq;


///////////// Cosine FFT /////////////
double *kx,*ky,*kz;
double *kx_sq,*ky_sq,*kz_sq;
double *kxyz;
double *connect_k;  // connection function //
//////////////////////////////////////


int ADI_Linear;





double *Px,*Py,*Pz;
double rsqt;
int nP,iP;
int Nx_A;


double ave_phi_P,ave_phi_ctr,ave_phi_plus,ave_phi_minus;  // averaged volume fraction each //
double ave_rho_P,ave_rho_ctr,ave_rho_plus,ave_rho_minus;  // averaged number density each //


double V_Ref_P,V_Ref_ctr,V_Ref_plus,V_Ref_minus,V_Ref_tot;


double ion_ratio;



////////////// Morphological peraramters ////////////
double ratio_y,ratio_z;



char FEname[30],phname[30],phname_elec[30],Wname[30];

int main(int argc, char **argv)
{
	double *wA,*wB,*eta,*phA,*phB;
	int i,j,k,in,iseed=-3;
	long ijk;
	int ip_site,j_site,k_site;
	int i1,i2;

	int is;

	double kb0;

	double xx,yy,zz,rsqt;
	double R0;




	FILE *fp;
	char comment[201];
	srand48(iseed);





	fp=fopen("ab.txt","r");
	fscanf(fp,"%d",&MaxIT);
	fscanf(fp,"%d,%d,%d,%d",&in,&SelfEnergy_type,&SelfEnergy_long,&Dim_Morphology);		//in=1: idens_graftuting configuration is given;
	fscanf(fp,"%d,%d,%d",&Nx,&Ny,&Nz);
	fscanf(fp,"%lf,%lf,%lf",&lx,&ratio_y,&ratio_z);
	fscanf(fp,"%lf,%d,%d",&xAB,&NA,&NB);
	fscanf(fp,"%d,%lf",&NA_chg,&ion_ratio);
	fscanf(fp,"%lf,%lf",&b0,&v0);
	fscanf(fp,"%lf,%lf",&eps_r_A,&eps_r_B);
	fscanf(fp,"%lf,%lf,%lf",&Z_plus,&Z_minus,&Z_polym);
	fscanf(fp,"%lf,%lf,%lf,%lf",&a_plus,&a_minus,&a_polym,&a_ctr);
	fscanf(fp,"%lf,%lf",&Length,&Temp);
	fscanf(fp,"%s",FEname);		//output file name for parameters;
	fscanf(fp,"%s",phname);		//output file name for configuration;
	fscanf(fp,"%s",phname_elec);		//output file name for configuration;
	fscanf(fp,"%s",Wname);		//output file name for W field;
	fscanf(fp,"%lf",&A_r);
	fscanf(fp,"%lf,%lf",&wopt,&wcmp);
	fscanf(fp,"%lf,%lf",&err_max_InComp,&err_max_FreeE);
	fscanf(fp,"%lf,%lf,%d",&wopt_PB,&Sm_PB,&MaxIT_PB);
	fscanf(fp,"%d",&PB_step);
		fscanf(fp,"%lf,%lf,%d",&wopt_u,&G_k_max,&G_Nk);
	fscanf(fp,"%lf,%d,%d,%d",&R_Green,&MaxIT_Green_ADI,&Step_u_L,&Step_elec_correl);
	fclose(fp);



	//printf("Pi: %.15f\n", M_PI);exit(0);


	Nm=NA+NB;
	fA=NA*1.0/Nm;
	printf("Nm=%d,NA=%d,NB=%d,fA=%10.2e\n",Nm,NA,NB,fA);

	NA_half=NA/2;



	dx=lx/Nx;
	//dy=ly/Ny;
	//dz=lz/Nz;

	if(Dim_Morphology==1)
	{
		dy=dx;
		ly=Ny*dy;

		dz=dx;
		lz=Nz*dz;
	}

	if(Dim_Morphology==2)
	{
		ly=lx*ratio_y;
		dy=ly/Ny;

		dz=dx;
		lz=Nz*dz;
	}

	if(Dim_Morphology==3)
	{
		ly=lx*ratio_y;
		dy=ly/Ny;

		lz=lx*ratio_z;
		dz=lz/Nz;
	}



	dxdy=pow((1.0*dx/dy),2);
	dxdz=pow((1.0*dx/dz),2);

	dxyz=dx*dy*dz;

	dx_sq=dx*dx;


	//printf("SpaceY=%d,SpaceY_half=%d\n",SpaceY,SpaceY_half);exit(0);




	NxNyNz=Nx*Ny*Nz;

	Nx2=Nx*2;
	Ny2=Ny*2;
	Nz2=Nz*2;



	wA=(double *)malloc(sizeof(double)*NxNyNz);
	wB=(double *)malloc(sizeof(double)*NxNyNz);
	phA=(double *)malloc(sizeof(double)*NxNyNz);
	phA_chg=(double *)malloc(sizeof(double)*NxNyNz);

	chg_index=(int *)malloc(sizeof(double)*NA);




	/*
	if(NA_chg==0)
	{
		for(is=0;is<NA;is++)
		{
			chg_index[is]=0;
		}

		NA_chg_check=0;
	}
	else if(NA_chg<NA_half)
	{
		for(is=0;is<NA;is++)
		{
			chg_index[is]=0;
		}

		step_chg=(int)(1.0*NA/NA_chg);

		step_chg_half=(int)(0.5*step_chg);


		NA_chg_check=0;
		for(is=step_chg_half;is<NA;is+=step_chg)
		{
			chg_index[is]=1;
			NA_chg_check+=1;
		}
	}
	else if(NA_chg<NA)
	{
		for(is=0;is<NA;is++)
		{
			chg_index[is]=1;
		}

		step_chg=(int)(1.0*NA/(NA-NA_chg));

		step_chg_half=(int)(0.5*step_chg);


		NA_chg_check=NA;
		for(is=step_chg_half;is<NA;is+=step_chg)
		{
			chg_index[is]=0;
			NA_chg_check-=1;
		}
	}
	else // NA_chg==NA
	{
		for(is=0;is<NA;is++)
		{
			chg_index[is]=1;
		}

		NA_chg_check=NA;
	}
	*/



	///////////// end-charge of A-block ////////////
	NA_chg_check=0;

	for(is=0;is<NA;is++)
	{
		//if(is>=1&&is<=48)
		if(is>0&&is<=NA_chg)
		{
			chg_index[is]=1;

			NA_chg_check+=1;
		}
		else
		{
			chg_index[is]=0;
		}
	}
	///////////// end-charge of A-block ////////////


	/*
	///////// check /////////
	NA_chg_check=0;
	for(is=0;is<=Nm;is++)
	{
		if(is<=5)
		{
			chg_index[is]=0;
		}
		else
		{
			chg_index[is]=1;

			NA_chg_check+=1;
		}
	}
	/////////////////////////
	*/



	
	Z_ctr=-Z_polym/fabs(Z_polym);
	N_ctr=NA_chg_check*(-Z_polym/Z_ctr);

	printf("Z_polym=%10.2e,Z_ctr=%10.2e\n",Z_polym,Z_ctr);//exit(0);
	printf("NA_chg=%d,NA_chg_check=%d,N_ctr=%d\n",NA_chg,NA_chg_check,N_ctr); //exit(0);


	f_chg=1.0*NA_chg_check/NA+ion_ratio;

		//f_chg=0.0;  // check //
	printf("f_chg=%10.3e\n",f_chg);


	fp=fopen("chg_index_check.dat","w");
	for(is=0;is<NA;is++)
	{
		fprintf(fp,"%d %d\n",is,chg_index[is]);
	}
	fclose(fp);



	Z_plus_sq=Z_plus*Z_plus;
	Z_minus_sq=Z_minus*Z_minus;
	Z_polym_sq=Z_polym*Z_polym;
	Z_ctr_sq=Z_ctr*Z_ctr;



	rx=(double *)malloc(sizeof(double)*Nx);
	ry=(double *)malloc(sizeof(double)*Ny);
	rz=(double *)malloc(sizeof(double)*Nz);

	rx_sq=(double *)malloc(sizeof(double)*Nx);


	phB=(double *)malloc(sizeof(double)*NxNyNz);

	eta=(double *)malloc(sizeof(double)*NxNyNz);


	for(ijk=0;ijk<NxNyNz;ijk++)
	{
		eta[ijk]=0.0;
	}



	pot_elec=(double *)malloc(sizeof(double)*NxNyNz);

	/*
	if(in==3)
	{
		for(ijk=0;ijk<NxNyNz;ijk++)
		{
			pot_elec[ijk]=0.0;  // initial //
		}
	}
	*/


	rho_elec=(double *)malloc(sizeof(double)*NxNyNz);
	rho_elec_plus=(double *)malloc(sizeof(double)*NxNyNz);
	rho_elec_minus=(double *)malloc(sizeof(double)*NxNyNz);
	rho_elec_polym=(double *)malloc(sizeof(double)*NxNyNz);  // in smaller box //
	rho_elec_ctr=(double *)malloc(sizeof(double)*NxNyNz);


	field_elec_sq=(double *)malloc(sizeof(double)*NxNyNz);
	field_elec_eps=(double *)malloc(sizeof(double)*NxNyNz);

	for(ijk=0;ijk<NxNyNz;ijk++)
	{
		field_elec_sq[ijk]=0.0;
		field_elec_eps[ijk]=0.0;
	}


	eps_prof=(double *)malloc(sizeof(double)*NxNyNz);
	eps_r_prof=(double *)malloc(sizeof(double)*NxNyNz);



	u_plus=(double *)malloc(sizeof(double)*NxNyNz);
	u_minus=(double *)malloc(sizeof(double)*NxNyNz);
	u_polym=(double *)malloc(sizeof(double)*NxNyNz);
	u_ctr=(double *)malloc(sizeof(double)*NxNyNz);


	u_plus_S=(double *)malloc(sizeof(double)*NxNyNz);
	u_minus_S=(double *)malloc(sizeof(double)*NxNyNz);
	u_polym_S=(double *)malloc(sizeof(double)*NxNyNz);
	u_ctr_S=(double *)malloc(sizeof(double)*NxNyNz);


	kappa=(double *)malloc(sizeof(double)*NxNyNz);
	kappa_sq=(double *)malloc(sizeof(double)*NxNyNz);



	wA_tot=(double **)malloc(sizeof(double)*NxNyNz);
	wB_tot=(double **)malloc(sizeof(double)*NxNyNz);
	for(ijk=0;ijk<NxNyNz;ijk++)
	{
		wA_tot[ijk]=(double *)malloc(sizeof(double)*NA);
		wB_tot[ijk]=(double *)malloc(sizeof(double)*NB);
	}


	/////// Error function ///////
	N_Erf=400000;
	dx_Erf=40.0/N_Erf;

	x_Erf=(double *)malloc(sizeof(double)*N_Erf);
	y_Erf=(double *)malloc(sizeof(double)*N_Erf);
	y_Erfc=(double *)malloc(sizeof(double)*N_Erf);

	function_Erf();





	Charge=1.6e-19;
	kbT=1.38e-23*Temp;

	c0_scale=6.022e23*1e3*pow(Length,3.0);

	c0_plus*=c0_scale;  // dimensionless cation concentration //
	c0_minus*=c0_scale;  // dimensionless anion concentration //
	eps_0=8.854e-12*kbT*Length/(Charge*Charge);  // dimensionless permittivity in vaccum //
	eps_A=eps_0*eps_r_A;  // dimensionless dielectric constant of polymer //
	eps_B=eps_0*eps_r_B;  // dimensionless dielectric constant of solvent //
	L_Bjer_S=1.0/(Pi_4*eps_0*eps_r_B);  // dimensionless Bjerrum length in solvent //
	L_Deby_S=sqrt(eps_0*eps_r_B/(Z_plus_sq*c0_plus+Z_minus_sq*c0_minus));  // dimensionless Debye length in solvent //

	kappa_bulk=1.0/L_Deby_S;
	kappa_sq_bulk=kappa_bulk*kappa_bulk;


		u_scale=1.0/(8.0*Pi*eps_0); printf("u_scale=%10.4e\n",u_scale); //exit(0);


	//b0=1.0;
	b0_sq=b0*b0;


	p0=pow(b0,3.0)/v0;



	/////////// volume of mobile ions ///////////
	v_plus=4.0*Pi/3*pow(a_plus,3.0);
	v_minus=4.0*Pi/3*pow(a_minus,3.0);
	v_ctr=4.0*Pi/3*pow(a_ctr,3.0);

	
	//////////// no excluded volume of ion /////////
	/*
	v_plus*=1e-23;
	v_minus*=1e-23;
	v_ctr*=1e-23;
	*/
	////////////////////////////////////////////////
	

	V_Ref_P=Nm*v0;
	V_Ref_ctr=N_ctr*v_ctr;
	V_Ref_plus=NA*ion_ratio*v_plus;
	V_Ref_minus=NA*ion_ratio*v_minus*fabs(1.0*Z_plus/Z_minus);

	V_Ref_tot=V_Ref_P+V_Ref_ctr+V_Ref_plus+V_Ref_minus;

	ave_phi_P=V_Ref_P/V_Ref_tot;
	ave_phi_ctr=V_Ref_ctr/V_Ref_tot;
	ave_phi_plus=V_Ref_plus/V_Ref_tot;
	ave_phi_minus=V_Ref_minus/V_Ref_tot;

	ave_rho_P=ave_phi_P/v0;
	ave_rho_ctr=ave_phi_ctr/v_ctr;
	ave_rho_plus=ave_phi_plus/v_plus;
	ave_rho_minus=ave_phi_minus/v_minus;


	printf("ave_phi_P=%10.2e,ave_phi_ctr=%10.2e,ave_phi_plus=%10.2e,ave_phi_minus=%10.2e\n",ave_phi_P,ave_phi_ctr,ave_phi_plus,ave_phi_minus); //exit(0);
	printf("ave_rho_P=%10.2e,ave_rho_ctr=%10.2e,ave_rho_plus=%10.2e,ave_rho_minus=%10.2e\n",ave_rho_P,ave_rho_ctr,ave_rho_plus,ave_rho_minus); //exit(0);
	/////////// volume of mobile ions ///////////



	v_plus_ratio=v_plus/v0;
	v_minus_ratio=v_minus/v0;
	v_ctr_ratio=v_ctr/v0;



	integ_cons=1.0/NxNyNz;
	//printf("integ_cons=%10.3e\n",integ_cons);exit(0);


	delt_AB_v0=(eps_A-eps_B)*v0;



	////////////// Green's function /////////////
	/*
	////////////////// 1D /////////////////
	G_dk_log=log(G_k_max)/G_Nk;  //printf("G_dk_log=%10.4e\n",G_dk_log); exit(0);
	G_k=(double *)malloc(sizeof(double)*G_Nk);
	G_dk=(double *)malloc(sizeof(double)*G_Nk);

	G_diff_k=(double *)malloc(sizeof(double)*G_Nk);
	G_diff_k_exact=(double *)malloc(sizeof(double)*G_Nk);

	for(k=0;k<G_Nk;k++)
	{
		G_k[k]=exp(k*G_dk_log)-1.0; //printf("%d %10.4e\n",k,G_k[k]);
	}

	for(k=0;k<G_Nk-1;k++)
	{
		G_dk[k]=G_k[k+1]-G_k[k]; //printf("%d %10.4e\n",k,G_dk[k]);
	}
	//exit(0);


	u_plus_L=(double *)malloc(sizeof(double)*Nx);
	u_minus_L=(double *)malloc(sizeof(double)*Nx);
	u_polym_L=(double *)malloc(sizeof(double)*Nx);
	u_ctr_L=(double *)malloc(sizeof(double)*Nx);
	*/

	////////////////// 3D /////////////////
	Nx_Green_half=(int)(R_Green/dx);
	Ny_Green_half=(int)(R_Green/dy);
	Nz_Green_half=(int)(R_Green/dz);

	Nx_Green=2*Nx_Green_half;
	Ny_Green=2*Ny_Green_half;
	Nz_Green=2*Nz_Green_half;

	NxNyNz_Green=Nx_Green*Ny_Green*Nz_Green;
	//printf("R_Green=%10.2e,Nx_Green=%d,NxNyNz_Green=%d\n",R_Green,Nx_Green,NxNyNz_Green);exit(0);



	f_Green=(double **)malloc(sizeof(double)*NxNyNz);
	f_Green0=(double **)malloc(sizeof(double)*NxNyNz);
	for(ijk=0;ijk<NxNyNz;ijk++)
	{
		f_Green[ijk]=(double *)malloc(sizeof(double)*NxNyNz_Green);
		f_Green0[ijk]=(double *)malloc(sizeof(double)*NxNyNz_Green);
	}


	u_plus_L=(double *)malloc(sizeof(double)*NxNyNz);
	u_minus_L=(double *)malloc(sizeof(double)*NxNyNz);
	u_polym_L=(double *)malloc(sizeof(double)*NxNyNz);
	u_ctr_L=(double *)malloc(sizeof(double)*NxNyNz);
	/////////////////////////////////////////////



	for(i=0;i<Nx;i++)
	{
		rx[i]=i*dx;
		rx_sq[i]=rx[i]*rx[i];
	}


	for(j=0;j<Ny;j++)
	{
		ry[j]=j*dy;
	}

	for(k=0;k<Nz;k++)
	{
		rz[k]=k*dz;
	}



	/////// Gaussian function ///////
	Gauss_prefactor_3D=pow(3.0/(Pi_2*b0_sq),1.5);
	//printf("Gauss_prefactor_3D=%10.3e\n",Gauss_prefactor_3D);exit(0);



	N_Gauss=50000;
	dx_Gauss=5.0*b0/N_Gauss;

	x_Gauss=(double *)malloc(sizeof(double)*N_Gauss);
	y_Gauss=(double *)malloc(sizeof(double)*N_Gauss);

	function_Gauss();





	//******************** cosine transform ************************
	kx=(double *)malloc(sizeof(double)*Nx);
	ky=(double *)malloc(sizeof(double)*Ny);
	kz=(double *)malloc(sizeof(double)*Nz);

	kx_sq=(double *)malloc(sizeof(double)*Nx);
	ky_sq=(double *)malloc(sizeof(double)*Ny);
	kz_sq=(double *)malloc(sizeof(double)*Nz);

	kxyz=(double *)malloc(sizeof(double)*NxNyNz);

	connect_k=(double *)malloc(sizeof(double)*NxNyNz);



	for(i=0;i<Nx;i++)
	{
		kx[i]=Pi*i*1.0/lx;
		kx_sq[i]=kx[i]*kx[i];
	}

	for(j=0;j<Ny;j++)
	{
		ky[j]=Pi*j*1.0/ly;
		//ky[j]=Pi*(j+0.5)*1.0/ly;  // shift 0.5 //
		ky_sq[j]=ky[j]*ky[j];
	}

	for(k=0;k<Nz;k++)
	{
		kz[k]=Pi*k*1.0/lz;
		//kz[k]=Pi*(k+0.5)*1.0/lz;  // shift 0.5 //
		kz_sq[k]=kz[k]*kz[k];
	}


	for(k=0;k<Nz;k++)for(j=0;j<Ny;j++)for(i=0;i<Nx;i++)
	{
		ijk=(long)((k*Ny+j)*Nx+i);
		kxyz[ijk]=kx_sq[i]+ky_sq[j]+kz_sq[k];


		connect_k[ijk]=exp(-1.0/6.0*b0_sq*kxyz[ijk]);  // Discrete Gaussian chain (DGC) //

		/*
		kb0=sqrt(kxyz[ijk])*b0;
		if(kb0==0)
		{
			connect_k[ijk]=1.0;  // Freely jointed chain (FJC) //
		}
		else
		{
			connect_k[ijk]=sin(kb0)/kb0;  // Freely jointed chain (FJC) //
		}
		*/
		

	}
	//******************** cosine transform ************************






	//**************************definition of surface field and confinement***********************
	for(ijk=0;ijk<NxNyNz;ijk++)
	{
		pot_elec[ijk]=0.0;
	}
	///////////////////////////////////////////////////////////////////////


	/***************Initialize wA, wB******************/
	if(in==1)
	{
		fp=fopen("pha.dat","r");

	    for(ijk=0;ijk<NxNyNz;ijk++)
		{
			fscanf(fp,"%lf %lf",&e2,&e3);

			phA[ijk]=e2;
			phB[ijk]=e3;

			wA[ijk]=xAB*phB[ijk];
			wB[ijk]=xAB*phA[ijk];

			wA[ijk]*=(1.0+A_r*(drand48()-0.5));
			wB[ijk]*=(1.0+A_r*(drand48()-0.5));
		}
	}
    else if(in==2)
	{
		fp=fopen("W.dat","r");

	    for(ijk=0;ijk<NxNyNz;ijk++)
		{
			fscanf(fp,"%lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf",&e1,&e2,&e3,&e4,&e5,&e6,&e7,&e8,&e9,&e10,&e11,&e12);

			wA[ijk]=e1*(1.0+A_r*(drand48()-0.5));
			wB[ijk]=e2*(1.0+A_r*(drand48()-0.5));
			eta[ijk]=e3*(1.0+A_r*(drand48()-0.5));
			pot_elec[ijk]=e4*(1.0+A_r*(drand48()-0.5));
			rho_elec_plus[ijk]=e5*c0_scale*(1.0+A_r*(drand48()-0.5));
			rho_elec_minus[ijk]=e6*c0_scale*(1.0+A_r*(drand48()-0.5));
			rho_elec_polym[ijk]=e7*c0_scale*(1.0+A_r*(drand48()-0.5));
			rho_elec_ctr[ijk]=e8*c0_scale*(1.0+A_r*(drand48()-0.5));
			u_plus[ijk]=e9*(1.0+A_r*(drand48()-0.5));
			u_minus[ijk]=e10*(1.0+A_r*(drand48()-0.5));
			u_polym[ijk]=e11*(1.0+A_r*(drand48()-0.5));
			u_ctr[ijk]=e12*(1.0+A_r*(drand48()-0.5));
		}


		if(f_chg==0)
		{
			for(ijk=0;ijk<NxNyNz;ijk++)
			{
				pot_elec[ijk]=0.0;
			}
		}

	}
	else if(in==31)  // Lamellae //
	{

		Nx_A=(int)(Nx*fA);

		for(k=0;k<Nz;k++)for(j=0;j<Ny;j++)for(i=0;i<Nx;i++)
		{

			ijk=(long)((k*Ny+j)*Nx+i);

			phA[ijk]=0.0;phB[ijk]=1.0;

			if(i<Nx_A)
			{
				phA[ijk]=1.0;phB[ijk]=0.0;
			}
		}


		for(ijk=0;ijk<NxNyNz;ijk++)
		{
			wA[ijk]=(xAB*phB[ijk])*(1.0+A_r*(drand48()-0.5));
			wB[ijk]=(xAB*phA[ijk])*(1.0+A_r*(drand48()-0.5));
			eta[ijk]=0.5*(wA[ijk]+wB[ijk]-xAB);
		}

	}
	else if(in==32)  // Cylinder (C6) //
	{
		nP=2;

		Px=(double *)malloc(sizeof(double)*nP);
		Py=(double *)malloc(sizeof(double)*nP);

		Px[0]=0.0;Py[0]=0.0;
		Px[1]=lx;Py[1]=ly;

		
	    for(k=0;k<Nz;k++)for(j=0;j<Ny;j++)for(i=0;i<Nx;i++)
		{

			ijk=(long)((k*Ny+j)*Nx+i);

			phA[ijk]=0.0;phB[ijk]=1.0;

			for(iP=0;iP<nP;iP++)
			{
				rsqt=(rx[i]-Px[iP])*(rx[i]-Px[iP])+(ry[j]-Py[iP])*(ry[j]-Py[iP]);
				rsqt=sqrt(rsqt);

				if(rsqt<0.3*lx)
				{
					phA[ijk]=1.0;phB[ijk]=0.0;
				}
			}
		}


		for(ijk=0;ijk<NxNyNz;ijk++)
		{
			wA[ijk]=(xAB*phB[ijk])*(1.0+A_r*(drand48()-0.5));
			wB[ijk]=(xAB*phA[ijk])*(1.0+A_r*(drand48()-0.5));
			eta[ijk]=0.5*(wA[ijk]+wB[ijk]-xAB);
		}

		free(Px);
		free(Py);

	}
	else if(in==321)  // Cylinder (C6) inverse //
	{
		nP=2;

		Px=(double *)malloc(sizeof(double)*nP);
		Py=(double *)malloc(sizeof(double)*nP);

		Px[0]=0.0;Py[0]=0.0;
		Px[1]=lx;Py[1]=ly;

		
	    for(k=0;k<Nz;k++)for(j=0;j<Ny;j++)for(i=0;i<Nx;i++)
		{

			ijk=(long)((k*Ny+j)*Nx+i);

			phA[ijk]=1.0;phB[ijk]=0.0;

			for(iP=0;iP<nP;iP++)
			{
				rsqt=(rx[i]-Px[iP])*(rx[i]-Px[iP])+(ry[j]-Py[iP])*(ry[j]-Py[iP]);
				rsqt=sqrt(rsqt);

				if(rsqt<0.3*lx)
				{
					phA[ijk]=0.0;phB[ijk]=1.0;
				}
			}
		}


		for(ijk=0;ijk<NxNyNz;ijk++)
		{
			wA[ijk]=(xAB*phB[ijk])*(1.0+A_r*(drand48()-0.5));
			wB[ijk]=(xAB*phA[ijk])*(1.0+A_r*(drand48()-0.5));
			eta[ijk]=0.5*(wA[ijk]+wB[ijk]-xAB);
		}

		free(Px);
		free(Py);

	}
	else if(in==33)  // Sph_Bcc //
	{

		nP=2;

		Px=(double *)malloc(sizeof(double)*nP);
		Py=(double *)malloc(sizeof(double)*nP);
		Pz=(double *)malloc(sizeof(double)*nP);

		Px[0]=0.0;Py[0]=0.0;Pz[0]=0.0;
		Px[1]=lx;Py[1]=ly;Pz[1]=lz;
		
		
		/*
		nP=9;

		Px=(double *)malloc(sizeof(double)*nP);
		Py=(double *)malloc(sizeof(double)*nP);
		Pz=(double *)malloc(sizeof(double)*nP);

		Px[0]=0.0;Py[0]=0.0;Pz[0]=0.0;
		Px[1]=lx;Py[1]=ly;Pz[1]=lz;
		Px[2]=0.0;Py[2]=ly;Pz[2]=lz;
		Px[3]=lx;Py[3]=0.0;Pz[3]=lz;
		Px[4]=lx;Py[4]=ly;Pz[4]=0.0;
		Px[5]=0.0;Py[5]=0.0;Pz[5]=lz;
		Px[6]=lx;Py[6]=0.0;Pz[6]=0.0;
		Px[7]=0.0;Py[7]=ly;Pz[7]=0.0;
		Px[8]=lx/2;Py[8]=ly/2;Pz[8]=lz/2;
		*/
		


		
	    for(k=0;k<Nz;k++)for(j=0;j<Ny;j++)for(i=0;i<Nx;i++)
		{

			ijk=(long)((k*Ny+j)*Nx+i);

			phA[ijk]=0.0;phB[ijk]=1.0;

			for(iP=0;iP<nP;iP++)
			{
				rsqt=(rx[i]-Px[iP])*(rx[i]-Px[iP])+(ry[j]-Py[iP])*(ry[j]-Py[iP])+(rz[k]-Pz[iP])*(rz[k]-Pz[iP]);
				rsqt=sqrt(rsqt);

				if(rsqt<0.3*lx)
				{
					phA[ijk]=1.0;phB[ijk]=0.0;
				}
			}
		}
		


		for(ijk=0;ijk<NxNyNz;ijk++)
		{
			wA[ijk]=(xAB*phB[ijk])*(1.0+A_r*(drand48()-0.5));
			wB[ijk]=(xAB*phA[ijk])*(1.0+A_r*(drand48()-0.5));
			eta[ijk]=0.5*(wA[ijk]+wB[ijk]-xAB);
		}

		free(Px);
		free(Py);
		free(Pz);

	}
	else if(in==331)  // Sph_Bcc_Inv //
	{

		nP=2;

		Px=(double *)malloc(sizeof(double)*nP);
		Py=(double *)malloc(sizeof(double)*nP);
		Pz=(double *)malloc(sizeof(double)*nP);

		Px[0]=0.0;Py[0]=0.0;Pz[0]=0.0;
		Px[1]=lx;Py[1]=ly;Pz[1]=lz;
		
		
		/*
		nP=9;

		Px=(double *)malloc(sizeof(double)*nP);
		Py=(double *)malloc(sizeof(double)*nP);
		Pz=(double *)malloc(sizeof(double)*nP);

		Px[0]=0.0;Py[0]=0.0;Pz[0]=0.0;
		Px[1]=lx;Py[1]=ly;Pz[1]=lz;
		Px[2]=0.0;Py[2]=ly;Pz[2]=lz;
		Px[3]=lx;Py[3]=0.0;Pz[3]=lz;
		Px[4]=lx;Py[4]=ly;Pz[4]=0.0;
		Px[5]=0.0;Py[5]=0.0;Pz[5]=lz;
		Px[6]=lx;Py[6]=0.0;Pz[6]=0.0;
		Px[7]=0.0;Py[7]=ly;Pz[7]=0.0;
		Px[8]=lx/2;Py[8]=ly/2;Pz[8]=lz/2;
		*/
		


		
	    for(k=0;k<Nz;k++)for(j=0;j<Ny;j++)for(i=0;i<Nx;i++)
		{

			ijk=(long)((k*Ny+j)*Nx+i);

			phA[ijk]=1.0;phB[ijk]=0.0;

			for(iP=0;iP<nP;iP++)
			{
				rsqt=(rx[i]-Px[iP])*(rx[i]-Px[iP])+(ry[j]-Py[iP])*(ry[j]-Py[iP])+(rz[k]-Pz[iP])*(rz[k]-Pz[iP]);
				rsqt=sqrt(rsqt);

				if(rsqt<0.3*lx)
				{
					phA[ijk]=0.0;phB[ijk]=1.0;
				}
			}
		}
		


		for(ijk=0;ijk<NxNyNz;ijk++)
		{
			wA[ijk]=(xAB*phB[ijk])*(1.0+A_r*(drand48()-0.5));
			wB[ijk]=(xAB*phA[ijk])*(1.0+A_r*(drand48()-0.5));
			eta[ijk]=0.5*(wA[ijk]+wB[ijk]-xAB);
		}

		free(Px);
		free(Py);
		free(Pz);

	}
	else if(in==346)  // Plumber's nightmare in A //
	{		
		

		
	    for(k=0;k<Nz;k++)for(j=0;j<Ny;j++)for(i=0;i<Nx;i++)
		{

			ijk=(long)((k*Ny+j)*Nx+i);

			phA[ijk]=0.0;phB[ijk]=1.0;

			//for(iP=0;iP<nP;iP++)
			//{
				rsqt=(ry[j]-0.0)*(ry[j]-0.0)+(rz[k]-0.0)*(rz[k]-0.0);
				rsqt=sqrt(rsqt);

				if(rsqt<0.2*lx)
				{
					phA[ijk]=1.0;phB[ijk]=0.0;
				}

				rsqt=(ry[j]-ly)*(ry[j]-ly)+(rz[k]-lz)*(rz[k]-lz);
				rsqt=sqrt(rsqt);

				if(rsqt<0.2*lx)
				{
					phA[ijk]=1.0;phB[ijk]=0.0;
				}

				rsqt=(rz[k]-0.0)*(rz[k]-0.0)+(rx[i]-0.0)*(rx[i]-0.0);
				rsqt=sqrt(rsqt);

				if(rsqt<0.2*lx)
				{
					phA[ijk]=1.0;phB[ijk]=0.0;
				}

				rsqt=(rz[k]-lz)*(rz[k]-lz)+(rx[i]-lx)*(rx[i]-lx);
				rsqt=sqrt(rsqt);

				if(rsqt<0.2*lx)
				{
					phA[ijk]=1.0;phB[ijk]=0.0;
				}

				rsqt=(rx[i]-0.0)*(rx[i]-0.0)+(ry[j]-0.0)*(ry[j]-0.0);
				rsqt=sqrt(rsqt);

				if(rsqt<0.2*lx)
				{
					phA[ijk]=1.0;phB[ijk]=0.0;
				}


				rsqt=(rx[i]-lx)*(rx[i]-lx)+(ry[j]-ly)*(ry[j]-ly);
				rsqt=sqrt(rsqt);

				if(rsqt<0.2*lx)
				{
					phA[ijk]=1.0;phB[ijk]=0.0;
				}
			//}
		}
		


		for(ijk=0;ijk<NxNyNz;ijk++)
		{
			wA[ijk]=(xAB*phB[ijk])*(1.0+A_r*(drand48()-0.5));
			wB[ijk]=(xAB*phA[ijk])*(1.0+A_r*(drand48()-0.5));
			eta[ijk]=0.5*(wA[ijk]+wB[ijk]-xAB);
		}


	}
	else if(in==3461)  // Plumber's nightmare in B //
	{		
		

		
	    for(k=0;k<Nz;k++)for(j=0;j<Ny;j++)for(i=0;i<Nx;i++)
		{

			ijk=(long)((k*Ny+j)*Nx+i);

			phA[ijk]=1.0;phB[ijk]=0.0;

			//for(iP=0;iP<nP;iP++)
			//{
				rsqt=(ry[j]-0.0)*(ry[j]-0.0)+(rz[k]-0.0)*(rz[k]-0.0);
				rsqt=sqrt(rsqt);

				if(rsqt<0.2*lx)
				{
					phA[ijk]=0.0;phB[ijk]=1.0;
				}

				rsqt=(ry[j]-ly)*(ry[j]-ly)+(rz[k]-lz)*(rz[k]-lz);
				rsqt=sqrt(rsqt);

				if(rsqt<0.2*lx)
				{
					phA[ijk]=0.0;phB[ijk]=1.0;
				}

				rsqt=(rz[k]-0.0)*(rz[k]-0.0)+(rx[i]-0.0)*(rx[i]-0.0);
				rsqt=sqrt(rsqt);

				if(rsqt<0.2*lx)
				{
					phA[ijk]=0.0;phB[ijk]=1.0;
				}

				rsqt=(rz[k]-lz)*(rz[k]-lz)+(rx[i]-lx)*(rx[i]-lx);
				rsqt=sqrt(rsqt);

				if(rsqt<0.2*lx)
				{
					phA[ijk]=0.0;phB[ijk]=1.0;
				}

				rsqt=(rx[i]-0.0)*(rx[i]-0.0)+(ry[j]-0.0)*(ry[j]-0.0);
				rsqt=sqrt(rsqt);

				if(rsqt<0.2*lx)
				{
					phA[ijk]=0.0;phB[ijk]=1.0;
				}


				rsqt=(rx[i]-lx)*(rx[i]-lx)+(ry[j]-ly)*(ry[j]-ly);
				rsqt=sqrt(rsqt);

				if(rsqt<0.2*lx)
				{
					phA[ijk]=0.0;phB[ijk]=1.0;
				}
			//}
		}
		


		for(ijk=0;ijk<NxNyNz;ijk++)
		{
			wA[ijk]=(xAB*phB[ijk])*(1.0+A_r*(drand48()-0.5));
			wB[ijk]=(xAB*phA[ijk])*(1.0+A_r*(drand48()-0.5));
			eta[ijk]=0.5*(wA[ijk]+wB[ijk]-xAB);
		}


	}
	else if(in==35)  // Sph_A15 //
	{

		nP=5;

		Px=(double *)malloc(sizeof(double)*nP);
		Py=(double *)malloc(sizeof(double)*nP);
		Pz=(double *)malloc(sizeof(double)*nP);

		Px[0]=0.0;Py[0]=0.0;Pz[0]=0.0;
		Px[1]=lx;Py[1]=ly;Pz[1]=lz;

		Px[2]=lx;Py[2]=ly*0.5;Pz[2]=0.0;
		Px[3]=lx*0.5;Py[3]=0.0;Pz[3]=lz;
		Px[4]=0.0;Py[4]=ly;Pz[4]=lz*0.5;
		

		
	    for(k=0;k<Nz;k++)for(j=0;j<Ny;j++)for(i=0;i<Nx;i++)
		{

			ijk=(long)((k*Ny+j)*Nx+i);

			phA[ijk]=0.0;phB[ijk]=1.0;

			for(iP=0;iP<nP;iP++)
			{
				rsqt=(rx[i]-Px[iP])*(rx[i]-Px[iP])+(ry[j]-Py[iP])*(ry[j]-Py[iP])+(rz[k]-Pz[iP])*(rz[k]-Pz[iP]);
				rsqt=sqrt(rsqt);

				if(rsqt<0.3*lx)
				{
					phA[ijk]=1.0;phB[ijk]=0.0;
				}
			}
		}
		


		for(ijk=0;ijk<NxNyNz;ijk++)
		{
			wA[ijk]=(xAB*phB[ijk])*(1.0+A_r*(drand48()-0.5));
			wB[ijk]=(xAB*phA[ijk])*(1.0+A_r*(drand48()-0.5));
			eta[ijk]=0.5*(wA[ijk]+wB[ijk]-xAB);
		}

		free(Px);
		free(Py);
		free(Pz);

	}
	else if(in==351)  // Sph_A15_Inv //
	{

		nP=5;

		Px=(double *)malloc(sizeof(double)*nP);
		Py=(double *)malloc(sizeof(double)*nP);
		Pz=(double *)malloc(sizeof(double)*nP);

		Px[0]=0.0;Py[0]=0.0;Pz[0]=0.0;
		Px[1]=lx;Py[1]=ly;Pz[1]=lz;

		Px[2]=lx;Py[2]=ly*0.5;Pz[2]=0.0;
		Px[3]=lx*0.5;Py[3]=0.0;Pz[3]=lz;
		Px[4]=0.0;Py[4]=ly;Pz[4]=lz*0.5;
		

		
	    for(k=0;k<Nz;k++)for(j=0;j<Ny;j++)for(i=0;i<Nx;i++)
		{

			ijk=(long)((k*Ny+j)*Nx+i);

			phA[ijk]=1.0;phB[ijk]=0.0;

			for(iP=0;iP<nP;iP++)
			{
				rsqt=(rx[i]-Px[iP])*(rx[i]-Px[iP])+(ry[j]-Py[iP])*(ry[j]-Py[iP])+(rz[k]-Pz[iP])*(rz[k]-Pz[iP]);
				rsqt=sqrt(rsqt);

				if(rsqt<0.3*lx)
				{
					phA[ijk]=0.0;phB[ijk]=1.0;
				}
			}
		}
		


		for(ijk=0;ijk<NxNyNz;ijk++)
		{
			wA[ijk]=(xAB*phB[ijk])*(1.0+A_r*(drand48()-0.5));
			wB[ijk]=(xAB*phA[ijk])*(1.0+A_r*(drand48()-0.5));
			eta[ijk]=0.5*(wA[ijk]+wB[ijk]-xAB);
		}

		free(Px);
		free(Py);
		free(Pz);

	}
	///////////////////////////////////////////////////////////////////////




		//////////////////////////
    	fp=fopen(FEname,"w");
    	fprintf(fp,"MaxIT=%d\n",MaxIT);
    	fprintf(fp,"xAB=%10.4e,Nm=%d,NA=%d,NB=%d\n",xAB,Nm,NA,NB);
    	fprintf(fp,"NA_chg=%d,NA_chg_check=%d,N_ctr=%d,f_chg=%10.3e\n",NA_chg,NA_chg_check,N_ctr,f_chg);
    		fprintf(fp,"\n");
    	//fprintf(fp,"L_Deby_S=%10.4e,L_Bjer_S=%10.4e\n",L_Deby_S,L_Bjer_S);
		fprintf(fp,"lx=%10.3e,ly=%10.3e,lz=%10.3e\n",lx,ly,lz);
		fprintf(fp,"Nx=%d,Ny=%d,Nz=%d\n",Nx,Ny,Nz);
		fprintf(fp,"dx=%10.3e,dy=%10.3e,dz=%10.3e\n",dx,dy,dz);
		fprintf(fp,"b0=%10.2e,v0=%10.2e,p0=%10.3e\n",b0,v0,p0);
		//fprintf(fp,"c0_plus=%10.4e,c0_minus=%10.4e\n",c0_plus/c0_scale,c0_minus/c0_scale);
		fprintf(fp,"ave_phi_plus=%10.3e,ave_phi_minus=%10.3e,ave_phi_P=%10.3e,ave_phi_ctr=%10.3e\n",ave_phi_plus,ave_phi_minus,ave_phi_P,ave_phi_ctr);
		fprintf(fp,"ave_rho_plus=%10.3e,ave_rho_minus=%10.3e,ave_rho_P=%10.3e,ave_rho_ctr=%10.3e\n",ave_rho_plus,ave_rho_minus,ave_rho_P,ave_rho_ctr);

		    fprintf(fp,"\n");

		fprintf(fp,"Z_plus=%10.2e,Z_minus=%10.2e,Z_polym=%10.2e,Z_ctr=%10.2e\n",Z_plus,Z_minus,Z_polym,Z_ctr);
		fprintf(fp,"a_plus=%10.3e,a_minus=%10.3e,a_polym=%10.3e,a_ctr=%10.3e\n",a_plus,a_minus,a_polym,a_ctr);
		fprintf(fp,"v_plus=%10.3e,v_minus=%10.3e,v_ctr=%10.3e\n",v_plus,v_minus,v_ctr);
		fprintf(fp,"v_plus_ratio=%10.3e,v_minus_ratio=%10.3e,v_ctr_ratio=%10.3e\n",v_plus_ratio,v_minus_ratio,v_ctr_ratio);
		fprintf(fp,"eps_r_A=%10.2e,eps_r_B=%10.2e\n",eps_r_A,eps_r_B);
		fprintf(fp,"eps_A=%10.4e,eps_B=%10.4e\n",eps_A,eps_B);
		fprintf(fp,"phB_bulk=%10.5e\n",phB_bulk);
		fprintf(fp,"A_r=%10.3e\n",A_r);
		fprintf(fp,"wopt=%10.3e,wcmp=%10.3e\n",wopt,wcmp);
		fprintf(fp,"err_max_InComp=%10.4e,err_max_FreeE=%10.4e\n",err_max_InComp,err_max_FreeE);
		fprintf(fp,"wopt_PB=%10.4e,Sm_PB=%10.4e,MaxIT_PB=%d\n",wopt_PB,Sm_PB,MaxIT_PB);
		fprintf(fp,"PB_step=%d\n",PB_step);
		//fprintf(fp,"u1_plus=%10.3e,u1_minus=%10.3e\n",u1_plus,u1_minus);
		fprintf(fp,"kappa_bulk=%10.4e,u2_plus=%10.4e,u2_minus=%10.4e,u2_ctr=%10.4e\n",kappa_bulk,u2_plus,u2_minus,u2_ctr);
			fprintf(fp,"wopt_u=%10.3e,G_k_max=%10.2e,G_Nk=%d\n",wopt_u,G_k_max,G_Nk);
		fprintf(fp,"MaxIT_Green_ADI=%d,Step_u_L=%d\n",MaxIT_Green_ADI,Step_u_L);
			fprintf(fp,"R_Green=%10.3e\n",R_Green);
		fprintf(fp,"Nx_Green=%d,Ny_Green=%d,Nz_Green=%d,NxNyNz_Green=%d\n",Nx_Green,Ny_Green,Nz_Green,NxNyNz_Green);
			fprintf(fp,"Step_elec_correl=%d\n",Step_elec_correl);
			
			if(in==0)fprintf(fp, "Random initial\n");
		if(in==1)fprintf(fp, "Read pha initial\n");
			if(in==2)fprintf(fp, "Read W initial\n");
		if(in==3)
		{
    		fprintf(fp,"Construct pha initial\n");
    	}
    	if(in==4)fprintf(fp, "Sph initial\n");

		if(SelfEnergy_type==0)fprintf(fp, "without self energy\n");

		if(SelfEnergy_type==1)
		{
			fprintf(fp, "with self energy\n");

			if(SelfEnergy_long==0)fprintf(fp, "without long-term\n");

			if(SelfEnergy_long==1)fprintf(fp, "with long-term, Dim_Morphology=%d\n",Dim_Morphology);
		}
		//if(ADI_Linear==1)fprintf(fp, "Linearized PB with ADI\n");
		fclose(fp);
		//////////////////////////

		printf("parameter over\n");



		freeE(wA,wB,phA,phB,eta);



	free(wA);
	free(wB);

	free(phA);
	free(phA_chg);
	free(phB);

	free(chg_index);


	free(eta);

	free(rx);
	free(ry);
	free(rz);

	//free(dx_rx_plus);
	//free(dx_rx_minus);

	free(rx_sq);

	free(pot_elec);
	free(rho_elec);
	free(rho_elec_plus);
	free(rho_elec_minus);
	free(rho_elec_polym);
	free(rho_elec_ctr);


	free(field_elec_sq);
	free(field_elec_eps);

	free(eps_prof);
	free(eps_r_prof);

	free(kappa);
	free(kappa_sq);


	for(ijk=0;ijk<NxNyNz;ijk++)
	{
		free(f_Green[ijk]);
		free(f_Green0[ijk]);
	}
	free(f_Green);
	free(f_Green0);


	free(x_Erf);
	free(y_Erf);
	free(y_Erfc);

	free(x_Gauss);
	free(y_Gauss);
	
	free(u_plus);
	free(u_minus);
	free(u_polym);
	free(u_ctr);

	free(u_plus_S);
	free(u_minus_S);
	free(u_polym_S);
	free(u_ctr_S);

	free(u_plus_L);
	free(u_minus_L);
	free(u_polym_L);
	free(u_ctr_L);

	free(G_k);
	free(G_dk);


	free(G_diff_k);

	free(G_diff_k_exact);




	for(ijk=0;ijk<NxNyNz;ijk++)
	{
		free(wA_tot[ijk]);
		free(wB_tot[ijk]);
	}
	free(wA_tot);
	free(wB_tot);


	free(kx);
	free(ky);
	free(kz);

	free(kx_sq);
	free(ky_sq);
	free(kz_sq);

	free(kxyz);


}

//********************Output configuration******************************

void write_ph(double *phA,double *phB)
{
	int ijk;

	FILE *fp=fopen(phname,"w");

	for(ijk=0;ijk<NxNyNz;ijk++)
	{
		fprintf(fp,"%10.5e %10.5e\n",phA[ijk],phB[ijk]);
	}

	fclose(fp);
}



void write_W(double *wA,double *wB,double *eta)
{
	int ijk;

	FILE *fp=fopen(Wname,"w");

	for(ijk=0;ijk<NxNyNz;ijk++)
	{
		fprintf(fp,"%10.5e %10.5e %10.5e %10.5e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e\n",
			wA[ijk],wB[ijk],eta[ijk],pot_elec[ijk],
			rho_elec_plus[ijk],rho_elec_minus[ijk],rho_elec_polym[ijk],rho_elec_ctr[ijk],
			u_plus[ijk],u_minus[ijk],u_polym[ijk],u_ctr[ijk]);
	}

	fclose(fp);
}





void write_elec()
{
	int ijk;

	FILE *fp=fopen(phname_elec,"w");

	for(ijk=0;ijk<NxNyNz;ijk++)
	{
		fprintf(fp,"%10.4e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e\n",
			//rho_elec_plus[ijk]/c0_scale,rho_elec_minus[ijk]/c0_scale,rho_elec_ctr[ijk]/c0_scale,u_plus[ijk],u_minus[ijk],u_polym[ijk],u_ctr[ijk]);
			rho_elec_plus[ijk],rho_elec_polym[ijk],rho_elec_ctr[ijk],u_plus[ijk],u_minus[ijk],u_polym[ijk],u_ctr[ijk]);
	}

	fclose(fp);
}



//*************************************main loop****************************************

double freeE(double *wA,double *wB,double *phA,double *phB,double *eta)
{
	int i,j,k,maxIter;
	long ijk;
	int is;

	double UAB;
	double psum,fpsum;

	double *waDiff,*wbDiff,inCompMax;

	double phA_M,phB_M;

	double epsAB_phAB_delt_psi;
	
	
        double *wAnew, *wBnew, err;


		waDiff=(double *)malloc(sizeof(double)*NxNyNz);
		wbDiff=(double *)malloc(sizeof(double)*NxNyNz);
		wAnew=(double *)malloc(sizeof(double)*NxNyNz);
		wBnew=(double *)malloc(sizeof(double)*NxNyNz);



    	maxIter=MaxIT;


    iter=1;		

	freeEnergy=0.0;


	FILE *fp=fopen("Iteration_sequence.dat","w");fclose(fp); // clear //
	fp=fopen("free_elec_correl.dat","w");fclose(fp); // clear //



	do
	{
        iter=iter+1;

        getConc_DiscreteGaussian(phA,phB,wA,wB,eta);

        /*
        for(ijk=0;ijk<NxNyNz;ijk++)  // homogeneous epsilon //
        {
        	eps_r_prof[ijk]=eps_r_B;

        	eps_prof[ijk]=eps_0*eps_r_prof[ijk];  // eps_r*eps_0 //
        }
        */

        for(ijk=0;ijk<NxNyNz;ijk++)
        {
        	eps_r_prof[ijk]=(phA[ijk]*eps_r_A+phB[ijk]*eps_r_B)/(phA[ijk]+phB[ijk]);  // eps_r //

        	eps_prof[ijk]=eps_0*eps_r_prof[ijk];  // eps_r*eps_0 //
        }

        /*
        FILE *fp=fopen("check_eps.dat","w");
		for(k=0;k<Nz;k++)for(j=0;j<Ny;j++)for(i=0;i<Nx;i++)
		{
			ijk=(long)((k*Ny+j)*Nx+i);
			
			fprintf(fp,"%d %d %d %10.3e\n",i,j,k,eps_prof[ijk]);
		}
		fclose(fp);exit(0);
		*/


        /**************************************** PB ****************************************/
        if(f_chg!=0)
        {
        	if(iter%PB_step==0)
        	{
        		solve_nabla_terms();

        		solve_PB_linearized_CosineFFT(eta);
        	}
        }
        /************************************** PB over **************************************/




		freeW=0.0;
		freeU=0.0;
		freeS=0.0;
		free_elec_polym=0.0;
		free_elec_laplace=0.0;
		free_elec_ion=0.0;
		free_eta=0.0;
		inCompMax=0.0;


        	for(ijk=0;ijk<NxNyNz;ijk++)
			{

                //epsAB_phAB_delt_psi=0.0;

                epsAB_phAB_delt_psi=delt_AB_v0*(0.5*field_elec_sq[ijk])/(phA[ijk]+phB[ijk])/(phA[ijk]+phB[ijk]);

                /*
                epsAB_phAB_delt_psi=delt_AB_v0*
                (0.5*field_elec_sq[ijk]+(u_plus[ijk]*rho_elec_plus[ijk]+u_minus[ijk]*rho_elec_minus[ijk]
                	+u_ctr[ijk]*rho_elec_ctr[ijk]-u_polym[ijk]*rho_elec_polym[ijk]/Nm)/eps_prof[ijk])
                /(phA[ijk]+phB[ijk])/(phA[ijk]+phB[ijk]);
                */
                
                eta[ijk]=0.5*(wA[ijk]+wB[ijk]-xAB*(1.0-v_plus*rho_elec_plus[ijk]-v_minus*rho_elec_minus[ijk]-v_ctr*rho_elec_ctr[ijk])
                +epsAB_phAB_delt_psi*(phB[ijk]-phA[ijk])); //+fc*pot_elec[ijk]


                psum=phA[ijk]+phB[ijk]+v_plus*rho_elec_plus[ijk]+v_minus*rho_elec_minus[ijk]+v_ctr*rho_elec_ctr[ijk]-1.0;



				fpsum=fabs(psum);
				if(fpsum>inCompMax)inCompMax=fpsum;

                wAnew[ijk]=xAB*phB[ijk]+eta[ijk]-epsAB_phAB_delt_psi*phB[ijk];
                wBnew[ijk]=xAB*phA[ijk]+eta[ijk]+epsAB_phAB_delt_psi*phA[ijk];


                waDiff[ijk]=wAnew[ijk]-wA[ijk];
                wbDiff[ijk]=wBnew[ijk]-wB[ijk];

                waDiff[ijk]+=wcmp*psum;
				wbDiff[ijk]+=wcmp*psum;



				freeU+=xAB*phA[ijk]*phB[ijk];
                freeW-=(wA[ijk]*phA[ijk]+wB[ijk]*phB[ijk]);

                free_eta-=eta[ijk]*(1.0-phA[ijk]-phB[ijk]);

        	}

			freeU*=integ_cons;
			freeW*=integ_cons;
			free_eta*=integ_cons;


			if(f_chg!=0)
			{
				for(ijk=0;ijk<NxNyNz;ijk++)
            	{
					//free_elec_polym-=fc/v0*phA[ijk]*pot_elec[ijk];      // without this term for discrete Gaussian chain with self-energy //
                	free_elec_laplace-=0.5*pot_elec[ijk]*rho_elec[ijk];  // 0.5*eps_prof[ijk]*field_elec_sq[ijk]; //
                	//free_elec_ion-=(rho_elec_plus[ijk]+rho_elec_minus[ijk]);
                }

				free_elec_laplace*=integ_cons*v0;
				//free_elec_ion*=integ_cons*v0;

				free_elec=free_elec_laplace; //+free_elec_ion;


				if(SelfEnergy_type==1)
				{
					if(iter%Step_elec_correl==0)
					//if(iter==1||iter%Step_elec_correl==0)
					{
						get_Free_elec_correl();
					}
				}

				if(SelfEnergy_type==1)free_elec+=free_elec_correl;

			}

			//freeS=-zs*Q2-dens_graft*log(Q_P)-dens_graft*N_ctr*log(Q_ctr);

			//freeS=-ave_phi_P/Nm*log(Q_P);
			freeS=(ave_phi_P/Nm)*log(ave_phi_P/(M_E*Nm*Q_P));
			if(N_ctr!=0)freeS+=(ave_phi_ctr/v_ctr_ratio)*log(ave_phi_ctr/(M_E*Q_ctr));
			if(ion_ratio!=0)freeS+=(ave_phi_plus/v_plus_ratio)*log(ave_phi_plus/(M_E*Q_plus))+(ave_phi_minus/v_minus_ratio)*log(ave_phi_minus/(M_E*Q_minus));


		freeOld=freeEnergy;
		freeEnergy=freeU+freeW+freeS+free_eta+free_elec;

                
			for(ijk=0;ijk<NxNyNz;ijk++)
			{
				wA[ijk]+=wopt*waDiff[ijk];
                wB[ijk]+=wopt*wbDiff[ijk];
			}


			freeDiff=fabs((freeEnergy-freeOld)/freeEnergy);
 

        	if(iter%100==0||iter>=maxIter)
        	{


				FILE *fp=fopen("printout.dat","w");
				fprintf(fp,"%d %10.3e %10.3e %10.9e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e\n",
					iter,lx,dx,freeEnergy,freeU,freeW+freeS,free_eta,free_elec,free_elec_correl,freeDiff,inCompMax,err_PB);
				fclose(fp);


				fp=fopen("Iteration_sequence.dat","a");
				fprintf(fp,"%d %10.9e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e\n",
					iter,freeEnergy,freeU,freeW+freeS,freeW,freeS,free_eta,free_elec,free_elec_correl,freeDiff,inCompMax,err_PB,phA[0]);
				fclose(fp);

				fp=fopen("free_elec_correl.dat","a");
				fprintf(fp,"%d %10.4e %10.4e %10.4e\n",iter,free_elec_correl,free_elec_correl_S,free_elec_correl_L);
				fclose(fp);


				k=0;j=0;

				fp=fopen("dens_x-axis.dat","w");
				for(i=0;i<Nx;i++)
				{
					ijk=(long)((k*Ny+j)*Nx+i);

					fprintf(fp,"%10.3e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e\n",
						rx[i],phA[ijk],phB[ijk],pot_elec[ijk],rho_elec_plus[ijk],rho_elec_minus[ijk],rho_elec_polym[ijk],rho_elec_ctr[ijk],rho_elec[ijk],
						u_plus[ijk],u_minus[ijk],u_polym[ijk],u_ctr[ijk]);

				}
				fclose(fp);



				k=Nz/2;j=0;

				fp=fopen("dens_x-axis_Lz_half.dat","w");
				for(i=0;i<Nx;i++)
				{
					ijk=(long)((k*Ny+j)*Nx+i);

					fprintf(fp,"%10.3e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e\n",
						rx[i],phA[ijk],phB[ijk],pot_elec[ijk],rho_elec_plus[ijk],rho_elec_minus[ijk],rho_elec_polym[ijk],rho_elec_ctr[ijk],rho_elec[ijk],
						u_plus[ijk],u_minus[ijk],u_polym[ijk],u_ctr[ijk]);

				}
				fclose(fp);


				k=Nz/2;j=Ny-1;

				fp=fopen("dens_x-axis_Lz_half_Ly.dat","w");
				for(i=0;i<Nx;i++)
				{
					ijk=(long)((k*Ny+j)*Nx+i);

					fprintf(fp,"%10.3e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e\n",
						rx[i],phA[ijk],phB[ijk],pot_elec[ijk],rho_elec_plus[ijk],rho_elec_minus[ijk],rho_elec_polym[ijk],rho_elec_ctr[ijk],rho_elec[ijk],
						u_plus[ijk],u_minus[ijk],u_polym[ijk],u_ctr[ijk]);

				}
				fclose(fp);

				/*
				fp=fopen("eps_x-axis.dat","w");
				for(i=0;i<Nx;i++)
				{
					ijk=(long)((k*Ny+j)*Nx+i);

					fprintf(fp,"%10.3e %10.4e \n",rx[i],eps_r_prof[ijk]);

				}
				fclose(fp);
				*/


				fp=fopen("selfenergy_S_and_L_x-axis.dat","w");
				for(i=0;i<Nx;i++)
				{
					ijk=(long)((k*Ny+j)*Nx+i);

					fprintf(fp,"%10.3e %10.4e %10.4e\n",rx[i],u_plus_S[ijk],u_plus_L[ijk]);
				}
				fclose(fp);



				if(Dim_Morphology>=2)
				{
					i=0;k=0;

					fp=fopen("dens_y-axis.dat","w");
					for(j=0;j<Ny;j++)
					{
						ijk=(long)((k*Ny+j)*Nx+i);

						fprintf(fp,"%10.2e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e\n",
							ry[j],phA[ijk],phB[ijk],pot_elec[ijk],rho_elec_plus[ijk],rho_elec_minus[ijk],rho_elec_polym[ijk],rho_elec_ctr[ijk],rho_elec[ijk],
							u_plus[ijk],u_minus[ijk],u_polym[ijk],u_ctr[ijk]);

					}
					fclose(fp);

					fp=fopen("selfenergy_S_and_L_y-axis.dat","w");
					for(j=0;j<Ny;j++)
					{
						ijk=(long)((k*Ny+j)*Nx+i);

						fprintf(fp,"%10.2e %10.4e %10.4e\n",ry[j],u_plus_S[ijk],u_plus_L[ijk]);
					}
					fclose(fp);

				}

			}


			printf(" %5d : %.3e, %.9e, %.3e, %.3e\n",iter, lx, freeEnergy, freeDiff, inCompMax);

			if(iter%100==0)
			{
				write_ph(phA,phB);
				write_W(wA,wB,eta);
				write_elec();
			}



		}while(iter<maxIter&&(inCompMax>err_max_InComp||freeDiff>err_max_FreeE||err_PB>Sm_PB||iter<23000));

		write_ph(phA,phB);
		write_W(wA,wB,eta);
		write_elec();



	free(waDiff);
	free(wbDiff);

    free(wAnew);
    free(wBnew);


}




double getConc_DiscreteGaussian(double *phlA,double *phlB,double *wA,double *wB,double *eta)
{
	int i,j,k,is;
	long ijk,ijk1;
	int ip_site,j_site,k_site;

	double **qA,**qcA;
	double **qB,**qcB;
	double **qJ,**qcJ;
	double *qInt;
	double fflA,fflB,ffl_ion;

	double exp_ion;




	//////////////////////// Polymer //////////////////////////
	qA=(double **)malloc(sizeof(double)*NxNyNz);
	qcA=(double **)malloc(sizeof(double)*NxNyNz);

	qB=(double **)malloc(sizeof(double)*NxNyNz);
	qcB=(double **)malloc(sizeof(double)*NxNyNz);

	qJ=(double **)malloc(sizeof(double)*NxNyNz);
	qcJ=(double **)malloc(sizeof(double)*NxNyNz);

	for(ijk=0;ijk<NxNyNz;ijk++)
	{
		qA[ijk]=(double *)malloc(sizeof(double)*NA);
		qcA[ijk]=(double *)malloc(sizeof(double)*NA);

		qB[ijk]=(double *)malloc(sizeof(double)*NB);
		qcB[ijk]=(double *)malloc(sizeof(double)*NB);

		qJ[ijk]=(double *)malloc(sizeof(double)*2);
		qcJ[ijk]=(double *)malloc(sizeof(double)*2);
	}

	qInt=(double *)malloc(sizeof(double)*NxNyNz);


	for(ijk=0;ijk<NxNyNz;ijk++)
	{
		for(is=0;is<NA;is++)
		{
			wA_tot[ijk][is]=wA[ijk]+(Z_polym*pot_elec[ijk]+u_polym[ijk])*chg_index[is];
		}

		for(is=0;is<NB;is++)
		{
			wB_tot[ijk][is]=wB[ijk];
		}
	}



	//////////////// q-forward //////////////
	for(ijk=0;ijk<NxNyNz;ijk++)
	{
		qInt[ijk]=exp(-wA_tot[ijk][0]);
	}
	sovChain_DiscreteGaussian_CosineFFT(qA,qInt,wA_tot,NA,1);  // qA


	for(ijk=0;ijk<NxNyNz;ijk++)
	{
		qInt[ijk]=qA[ijk][NA-1];
	}
	sovChain_DiscreteGaussian_CosineFFT(qJ,qInt,wB_tot,2,1);  // qJ


	for(ijk=0;ijk<NxNyNz;ijk++)
	{
		qInt[ijk]=qJ[ijk][1];
	}
	sovChain_DiscreteGaussian_CosineFFT(qB,qInt,wB_tot,NB,1);  // qB



	//////////////// q-backward //////////////
	for(ijk=0;ijk<NxNyNz;ijk++)
	{
		qInt[ijk]=exp(-wB_tot[ijk][NB-1]);
	}
	sovChain_DiscreteGaussian_CosineFFT(qcB,qInt,wB_tot,NB,-1);  // qcB


	for(ijk=0;ijk<NxNyNz;ijk++)
	{
		qInt[ijk]=qcB[ijk][0];
	}
	sovChain_DiscreteGaussian_CosineFFT(qcJ,qInt,wA_tot,2,-1);  // qcJ


	for(ijk=0;ijk<NxNyNz;ijk++)
	{
		qInt[ijk]=qcJ[ijk][0];
	}
	sovChain_DiscreteGaussian_CosineFFT(qcA,qInt,wA_tot,NA,-1);  // qcA



	Q_P=0.0;
	for(ijk=0;ijk<NxNyNz;ijk++)
  	{
		Q_P+=qcA[ijk][0];
	}
	Q_P*=integ_cons;
	//printf("Q_P=%10.3e\n",Q_P);exit(0);


/*
	///////////////////////// check ////////////////////////
	printf("A-block\n");
	for(is=0;is<NA;is++)
	{
		Q_P=0.0;
		for(ijk=0;ijk<NxNyNz;ijk++)
		{
			Q_P+=qA[ijk][is]*qcA[ijk][is]*exp(wA_tot[ijk][is]);
		}
		Q_P*=integ_cons;

		printf("A-block,is=%d,Q_P=%10.3e\n",is,Q_P);
	}
	printf("\n");

	printf("B-block\n");
	for(is=0;is<NB;is++)
	{
		Q_P=0.0;
		for(ijk=0;ijk<NxNyNz;ijk++)
		{
			Q_P+=qB[ijk][is]*qcB[ijk][is]*exp(wB_tot[ijk][is]);
		}
		Q_P*=integ_cons;

		printf("B-block,is=%d,Q_P=%10.3e\n",is,Q_P);
	}
	exit(0);
	///////////////////////// check over ////////////////////////	
*/



	fflA=ave_phi_P/Q_P/Nm;
	fflB=ave_phi_P/Q_P/Nm;

	for(ijk=0;ijk<NxNyNz;ijk++)
	{
		phlA[ijk]=0.0;
		phlB[ijk]=0.0;

		for(is=0;is<NA;is++)
		{
			phlA[ijk]+=qA[ijk][is]*exp(wA_tot[ijk][is])*qcA[ijk][is];
		}
		phlA[ijk]*=fflA;

		for(is=0;is<NB;is++)
		{
			phlB[ijk]+=qB[ijk][is]*exp(wB_tot[ijk][is])*qcB[ijk][is];
		}
		phlB[ijk]*=fflB;
	}


	for(ijk=0;ijk<NxNyNz;ijk++)
	{
		phA_chg[ijk]=0.0;

		for(is=0;is<NA;is++)
		{
			phA_chg[ijk]+=qA[ijk][is]*exp(wA_tot[ijk][is])*qcA[ijk][is]*chg_index[is];
		}
		phA_chg[ijk]*=fflA;
	}



	for(ijk=0;ijk<NxNyNz;ijk++)
	{
		free(qA[ijk]);
		free(qcA[ijk]);

		free(qB[ijk]);
		free(qcB[ijk]);

		free(qJ[ijk]);
		free(qcJ[ijk]);
	}
	free(qA);
	free(qcA);

	free(qB);
	free(qcB);

	free(qJ);
	free(qcJ);

	free(qInt);
  	///////////////////////////////////////////////////////////


	/*
  	//////////////////////// Solvent //////////////////////////
  	Q2=0.0;
  	for(ijk=0;ijk<NxNyNz;ijk++)
  	{
  		phlB[ijk]=zs*exp(-wB[ijk]);
  		Q2+=exp(-wB[ijk]);
  	}
  	Q2*=integ_cons;

  	//phlB[0]=1.0-phlA[0];
  	///////////////////////////////////////////////////////////
  	*/


  	//////////////////////// counterion //////////////////////////
  	Q_ctr=0.0;
  	for(ijk=0;ijk<NxNyNz;ijk++)
  	{
  		exp_ion=exp(-Z_ctr*pot_elec[ijk]-u_ctr[ijk]-v_ctr_ratio*eta[ijk]);

  		rho_elec_ctr[ijk]=exp_ion;

  		Q_ctr+=exp_ion;
  	}
  	Q_ctr*=integ_cons;


  	ffl_ion=ave_rho_ctr/Q_ctr;

  	for(ijk=0;ijk<NxNyNz;ijk++)
  	{
  		rho_elec_ctr[ijk]*=ffl_ion;
  	}
  	//printf("rho_elec_ctr=%10.2e,%10.2e,%10.2e\n",rho_elec_ctr[0],rho_elec_ctr[50],rho_elec_ctr[100]);exit(0);
  	///////////////////////////////////////////////////////////



  	//////////////////////// cation //////////////////////////
  	Q_plus=0.0;
  	for(ijk=0;ijk<NxNyNz;ijk++)
  	{
  		exp_ion=exp(-Z_plus*pot_elec[ijk]-u_plus[ijk]-v_plus_ratio*eta[ijk]);

  		rho_elec_plus[ijk]=exp_ion;

  		Q_plus+=exp_ion;
  	}
  	Q_plus*=integ_cons;


  	ffl_ion=ave_rho_plus/Q_plus;

  	for(ijk=0;ijk<NxNyNz;ijk++)
  	{
  		rho_elec_plus[ijk]*=ffl_ion;
  	}
  	///////////////////////////////////////////////////////////



  	//////////////////////// anion //////////////////////////
  	Q_minus=0.0;
  	for(ijk=0;ijk<NxNyNz;ijk++)
  	{
  		exp_ion=exp(-Z_minus*pot_elec[ijk]-u_minus[ijk]-v_minus_ratio*eta[ijk]);

  		rho_elec_minus[ijk]=exp_ion;

  		Q_minus+=exp_ion;
  	}
  	Q_minus*=integ_cons;


  	ffl_ion=ave_rho_minus/Q_minus;

  	for(ijk=0;ijk<NxNyNz;ijk++)
  	{
  		rho_elec_minus[ijk]*=ffl_ion;
  	}
  	///////////////////////////////////////////////////////////


}




void sovChain_DiscreteGaussian_CosineFFT(double **g,double *g_in,double **w,int ns,int sign)
{
    int i,j,k,is;
    long ijk;

    double **exp_w;
	double *func_in,*func_out;

	fftw_plan p_forward, p_backward;



	func_in=(double *)malloc(sizeof(double)*NxNyNz);
	func_out=(double *)malloc(sizeof(double)*NxNyNz);

	exp_w=(double **)malloc(sizeof(double)*NxNyNz);
	for(ijk=0;ijk<NxNyNz;ijk++)
	{
		exp_w[ijk]=(double *)malloc(sizeof(double)*ns);
	}


	for(ijk=0;ijk<NxNyNz;ijk++)
	{
		for(is=0;is<ns;is++)
		{
			exp_w[ijk][is]=exp(-w[ijk][is]);

		}
	}


	p_forward = fftw_plan_r2r_3d(Nz, Ny, Nx, func_in, func_out, FFTW_REDFT10, FFTW_REDFT10, FFTW_REDFT10, FFTW_ESTIMATE);
	p_backward = fftw_plan_r2r_3d(Nz, Ny, Nx, func_out, func_in, FFTW_REDFT01, FFTW_REDFT01, FFTW_REDFT01, FFTW_ESTIMATE);

	//p_forward = fftw_plan_r2r_1d(Nx, func_in, func_out, FFTW_REDFT10, FFTW_ESTIMATE);
	//p_backward = fftw_plan_r2r_1d(Nx, func_out, func_in, FFTW_REDFT01, FFTW_ESTIMATE);


	if(sign==1)
	{

		is=0;
		for(ijk=0;ijk<NxNyNz;ijk++)
		{
			g[ijk][is]=g_in[ijk];
		}


    	for(is=1;is<ns;is++)
    	{
    		for(ijk=0;ijk<NxNyNz;ijk++)
			{
				func_in[ijk]=g[ijk][is-1];
			}
			fftw_execute(p_forward);

			for(ijk=0;ijk<NxNyNz;ijk++)
			{
				func_out[ijk]*=connect_k[ijk];
			}
			fftw_execute(p_backward);

			for(ijk=0;ijk<NxNyNz;ijk++)
			{
				g[ijk][is]=exp_w[ijk][is]*func_in[ijk]/(8.0*NxNyNz);
			}

    	}

	}




	if(sign==-1)
	{
		is=ns-1;
		for(ijk=0;ijk<NxNyNz;ijk++)
		{
    		g[ijk][is]=g_in[ijk];
    	}

    	for(is=ns-2;is>=0;is--)
    	{
    		for(ijk=0;ijk<NxNyNz;ijk++)
			{
				func_in[ijk]=g[ijk][is+1];
			}
			fftw_execute(p_forward);

			for(ijk=0;ijk<NxNyNz;ijk++)
			{
				func_out[ijk]*=connect_k[ijk];
			}
			fftw_execute(p_backward);

			for(ijk=0;ijk<NxNyNz;ijk++)
			{
				g[ijk][is]=exp_w[ijk][is]*func_in[ijk]/(8.0*NxNyNz);
			}
    	}

	}



	fftw_destroy_plan(p_forward);
	fftw_destroy_plan(p_backward);

	free(func_in);
	free(func_out);

	for(ijk=0;ijk<NxNyNz;ijk++)
	{
		free(exp_w[ijk]);
	}
	free(exp_w);


}  // sovDif_CR_brush_DiscreteGaussian over //





void solve_PB_linearized_CosineFFT(double *eta)
{
    int i,j,k;
    int i1,i2;
    long ijk;

    int iter_PB;

    double err_max,err_check;

    double *pot_elec_old;

    double *func_in,*func_out;

    double prefactor_psi;

    fftw_plan p_forward, p_backward;


    pot_elec_old=(double *)malloc(sizeof(double)*NxNyNz);

    func_in=(double *)malloc(sizeof(double)*NxNyNz);
    func_out=(double *)malloc(sizeof(double)*NxNyNz);



    p_forward = fftw_plan_r2r_3d(Nz, Ny, Nx, func_in, func_out, FFTW_REDFT10, FFTW_REDFT10, FFTW_REDFT10, FFTW_ESTIMATE);
	p_backward = fftw_plan_r2r_3d(Nz, Ny, Nx, func_out, func_in, FFTW_REDFT01, FFTW_REDFT01, FFTW_REDFT01, FFTW_ESTIMATE);

	//p_forward = fftw_plan_r2r_1d(Nx, func_in, func_out, FFTW_REDFT10, FFTW_ESTIMATE);
	//p_backward = fftw_plan_r2r_1d(Nx, func_out, func_in, FFTW_REDFT01, FFTW_ESTIMATE);



	prefactor_psi=1e2; //*kappa_sq_bulk;


    iter_PB=0;

	do
	{
        iter_PB=iter_PB+1;

        for(ijk=0;ijk<NxNyNz;ijk++)
        {
       		pot_elec_old[ijk]=pot_elec[ijk];

			rho_elec_polym[ijk]=phA_chg[ijk]/v0;

			rho_elec[ijk]=Z_plus*rho_elec_plus[ijk]+Z_minus*rho_elec_minus[ijk]+Z_polym*rho_elec_polym[ijk]+Z_ctr*rho_elec_ctr[ijk];
		}


        ////////////////////////// self energy ////////////////////////// 
        getSelfenergy();
        /////////////////////////////////////////////////////////////////



        ////////// Cosine FFT solver //////////// 
        for(ijk=0;ijk<NxNyNz;ijk++)
        {
			func_in[ijk]=(rho_elec[ijk]+field_elec_eps[ijk])/eps_prof[ijk]+prefactor_psi*pot_elec_old[ijk];
		}
		fftw_execute(p_forward);



		for(ijk=0;ijk<NxNyNz;ijk++)
        {
        	func_out[ijk]/=(kxyz[ijk]+prefactor_psi);
		}
		fftw_execute(p_backward);

		for(ijk=0;ijk<NxNyNz;ijk++)
		{
			func_in[ijk]/=(8.0*NxNyNz);
		}



		for(ijk=0;ijk<NxNyNz;ijk++)
		{
    		pot_elec[ijk]=wopt_PB*func_in[ijk]+(1.0-wopt_PB)*pot_elec_old[ijk];
   		}

		err_max=0.0;
		for(ijk=0;ijk<NxNyNz;ijk++)
		{
			err_check=pow((pot_elec[ijk]-pot_elec_old[ijk]),2);
			if(err_check>err_max)err_max=err_check;
		}
		err_max=sqrt(err_max);



				if(SelfEnergy_type==0||SelfEnergy_long==0)
				{
					if(iter_PB%50==0)
					{
						printf("iter_PB=%d,err_max_PB=%10.5e\n",iter_PB,err_max);  // check //
					}
				}
				else
				{
					if(iter_PB%1==0)
					{
						printf("iter_PB=%d,err_max_PB=%10.5e\n",iter_PB,err_max);  // check //
					}
				}


	}while(err_max>Sm_PB&&iter_PB<MaxIT_PB);

	//if(iter%20==0)printf("iter=%d,err_max_PB=%10.5e,iter_PB=%d\n",iter,err_max,iter_PB);  // check //

	err_PB=err_max;


	free(pot_elec_old);

	free(func_in);
	free(func_out);


}
//////////////////// solve_PB_linearized_CosineFFT over ///////////////////////////






void solve_nabla_terms()
{
    int i,j,k;
    int i1,i2,j1,j2,k1,k2;
    long ijk,ijk1,ijk2;

    double *field_elec,*nabla_eps;


    /////////////// x-direction ////////////////
    field_elec=(double *)malloc(sizeof(double)*Nx);
    nabla_eps=(double *)malloc(sizeof(double)*Nx);

    for(k=0;k<Nz;k++)for(j=0;j<Ny;j++)
    {
    	for(i=0;i<Nx;i++)
		{
			ijk=(long)((k*Ny+j)*Nx+i);

			if(i>0&&i<Nx-1)
			{
				i1=i-1;
				i2=i+1;

				ijk1=(long)((k*Ny+j)*Nx+i1);
				ijk2=(long)((k*Ny+j)*Nx+i2);

				field_elec[i]=0.5*(pot_elec[ijk2]-pot_elec[ijk1])/dx;
				nabla_eps[i]=0.5*(eps_prof[ijk2]-eps_prof[ijk1])/dx;

				field_elec_sq[ijk]=field_elec[i]*field_elec[i];
				field_elec_eps[ijk]=field_elec[i]*nabla_eps[i];
			}
			else
			{
				field_elec_sq[ijk]=0.0;
				field_elec_eps[ijk]=0.0;
			}

		}
	}
	free(field_elec);
	free(nabla_eps);


    /////////////// y-direction ////////////////
    field_elec=(double *)malloc(sizeof(double)*Ny);
    nabla_eps=(double *)malloc(sizeof(double)*Ny);

    for(k=0;k<Nz;k++)for(i=0;i<Nx;i++)
    {
    	for(j=0;j<Ny;j++)
		{
			ijk=(long)((k*Ny+j)*Nx+i);

			if(j>0&&j<Ny-1)
			{

				j1=j-1;
				j2=j+1;

				ijk1=(long)((k*Ny+j1)*Nx+i);
				ijk2=(long)((k*Ny+j2)*Nx+i);

				field_elec[j]=0.5*(pot_elec[ijk2]-pot_elec[ijk1])/dy;
				nabla_eps[j]=0.5*(eps_prof[ijk2]-eps_prof[ijk1])/dy;

				field_elec_sq[ijk]+=field_elec[j]*field_elec[j];
				field_elec_eps[ijk]+=field_elec[j]*nabla_eps[j];
			}
			else
			{
				field_elec_sq[ijk]+=0.0;
				field_elec_eps[ijk]+=0.0;
			}
		}
	}
	free(field_elec);
	free(nabla_eps);


	/////////////// z-direction ////////////////
    field_elec=(double *)malloc(sizeof(double)*Nz);
    nabla_eps=(double *)malloc(sizeof(double)*Nz);

    for(j=0;j<Ny;j++)for(i=0;i<Nx;i++)
    {
    	for(k=0;k<Nz;k++)
		{
			ijk=(long)((k*Ny+j)*Nx+i);

			if(k>0&&k<Nz-1)
			{
				k1=k-1;
				k2=k+1;

				ijk1=(long)((k1*Ny+j)*Nx+i);
				ijk2=(long)((k2*Ny+j)*Nx+i);

				field_elec[k]=0.5*(pot_elec[ijk2]-pot_elec[ijk1])/dz;
				nabla_eps[k]=0.5*(eps_prof[ijk2]-eps_prof[ijk1])/dz;

				field_elec_sq[ijk]+=field_elec[k]*field_elec[k];
				field_elec_eps[ijk]+=field_elec[k]*nabla_eps[k];
			}
			else
			{
				field_elec_sq[ijk]+=0.0;
				field_elec_eps[ijk]+=0.0;
			}
		}

	}
	free(field_elec);
	free(nabla_eps);

}
//////////////////// solve_nabla_terms over ///////////////////////////




void solve_eq_tridiag(int n,double *in,double *out,double **aij)   //  Reflection BC at left end; natural BC at right end //
{
    int i, j, k;
    double multip;



    multip=1.0/aij[0][1];
    aij[0][2]*=multip;
    in[0]*=multip;

    //aij[0][1]=1.0;


   	for(i=1;i<n-1;i++)
   	//for(i=1;i<n;i++)
    {
        multip=1.0/aij[i][0];
        for(j=1;j<3;j++)
        {
            aij[i][j]*=multip;
        }
        in[i]*=multip;

        //aij[i][0]=1.0;
    }

    for(i=1;i<n-1;i++)
   	//for(i=1;i<n;i++)
    {
        multip=1.0/(aij[i][1]-aij[i-1][2]);

        aij[i][2]*=multip;
        in[i]=(in[i]-in[i-1])*multip;

        //aij[i][1]=1.0;
    }

    for(i=n-2;i>=0;i--)
    {
        in[i]-=aij[i][2]*in[i+1];
    }


    for(i=0;i<n;i++)
    {
        out[i]=in[i];
    }

    //printf("in[n-1]=%10.4e\n",in[n-1]);exit(0);

}






void solve_eq_tridiag_1st(int n,double *in,double *out,double **aij)   //  Reflection BC at both ends //
{
    int i, j, k;
    double multip;



    multip=1.0/aij[0][1];
    aij[0][2]*=multip;
    in[0]*=multip;

    //aij[0][1]=1.0;


   	//for(i=1;i<n-1;i++)
   	for(i=1;i<n;i++)
    {
        multip=1.0/aij[i][0];
        for(j=1;j<3;j++)
        {
            aij[i][j]*=multip;
        }
        in[i]*=multip;

        //aij[i][0]=1.0;
    }

    //for(i=1;i<n-1;i++)
   	for(i=1;i<n;i++)
    {
        multip=1.0/(aij[i][1]-aij[i-1][2]);

        aij[i][2]*=multip;
        in[i]=(in[i]-in[i-1])*multip;

        //aij[i][1]=1.0;
    }

    for(i=n-2;i>=0;i--)
    {
        in[i]-=aij[i][2]*in[i+1];
    }


    for(i=0;i<n;i++)
    {
        out[i]=in[i];
    }

    //printf("in[n-1]=%10.4e\n",in[n-1]);exit(0);

}



void solve_eq_tridiag_2nd(int n,double *in,double *out,double **aij)   //  Natural BC at both ends //
{
    int i, j, k;
    double multip;



    multip=1.0/aij[0][1];
    aij[0][2]*=multip;
    in[0]*=multip;

    //aij[0][1]=1.0;


   	for(i=1;i<n-1;i++)
   	//for(i=1;i<n;i++)
    {
        multip=1.0/aij[i][0];
        for(j=1;j<3;j++)
        {
            aij[i][j]*=multip;
        }
        in[i]*=multip;

        //aij[i][0]=1.0;
    }

    for(i=1;i<n-1;i++)
   	//for(i=1;i<n;i++)
    {
        multip=1.0/(aij[i][1]-aij[i-1][2]);

        aij[i][2]*=multip;
        in[i]=(in[i]-in[i-1])*multip;

        //aij[i][1]=1.0;
    }

    //for(i=n-2;i>=0;i--)
    for(i=n-2;i>0;i--)
    {
        in[i]-=aij[i][2]*in[i+1];
    }


    for(i=0;i<n;i++)
    {
        out[i]=in[i];
    }

}




void function_Erf()
{
	int i;
	double sum;


	sum=0.0;
	for(i=0;i<N_Erf;i++)
	{
		x_Erf[i]=i*dx_Erf;
		sum+=2.0/Pi_sqrt*exp(-x_Erf[i]*x_Erf[i])*dx_Erf;
		y_Erf[i]=sum;
		y_Erfc[i]=1-sum;
	}

}




void function_Gauss()
{
	int i;
	double prefactor;


	prefactor=3.0/(2.0*Pi*b0_sq);
	prefactor=pow(prefactor,0.5);


	for(i=0;i<N_Gauss;i++)
	{
		x_Gauss[i]=i*dx_Gauss;
		y_Gauss[i]=prefactor*exp(-3.0*x_Gauss[i]*x_Gauss[i]/(2.0*b0_sq));
	}

}





void solve_Green(int n,double *gA,double *gB,double gC,double gD,int gj)
{
   	int i;
	double *func_in,*func_out,**Mij;

	double wk,delk,g_exact;


	func_in=(double *)malloc(sizeof(double)*n);
	func_out=(double *)malloc(sizeof(double)*n);

	Mij=(double **)malloc(sizeof(double)*n);
  	for(i=0;i<n;i++)
  	{
    	Mij[i]=(double *)malloc(sizeof(double)*3);
  	}


  	G_out=0.0; //clear //

  	for(i=0;i<n;i++)
    {
    	if(i==gj)
    	{
    		func_in[i]=gB[i];
    	}
    	else
    	{
    		func_in[i]=0.0;
    	}
    }

  	for(i=0;i<n;i++)
    {
        if(i==0)
        {
            Mij[i][0]=0.0;
            Mij[i][1]=gC;
            Mij[i][2]=1.0;
       	}
        else if(i==n-1)
       	{

            Mij[i][0]=1.0;
           	Mij[i][1]=gD;
            Mij[i][2]=0.0;
        }
        else
        {
            Mij[i][0]=1.0;
            Mij[i][1]=gA[i];
            Mij[i][2]=1.0;
        }
    }


    //solve_eq_tridiag(n,func_in,func_out,Mij);
    solve_eq_tridiag_1st(n,func_in,func_out,Mij);

  	G_out=func_out[gj];
  	//printf("G_out=%10.4e\n",G_out); //exit(0);  // check //



	free(func_in);
	free(func_out);

	for(i=0;i<n;i++)
	{
		free(Mij[i]);
	}
	free(Mij);

}




void Simpson_integral(int n,double h_simp,double *y_simp)
{
	int i,j;
	int n_half;
	double yA,yB,yC;


	n_half=n/2;

	func_out_Simpson=0.0;

	for(j=0;j<n_half-1;j++)
	{

		i=2*j;

		if(y_simp[i]!=0)
		{
			yA=y_simp[i];
			yB=y_simp[i+1];
			yC=y_simp[i+2];

			func_out_Simpson+=h_simp/3.0*(yA+4.0*yB+yC);
		}

	}

	//printf("func_out_Simpson=%10.3e\n",func_out_Simpson);exit(0);

}





void Simpson_integral_diff_h(int n,double *h_simp,double *y_simp)
{
	int i,j;
	int n_half;
	double A,B,C,D;
	double yA,yB,yC;
	double out;


	n_half=n/2;

	out=0.0;

	for(j=0;j<n_half-1;j++)
	{
		i=2*j;

		A=2.0-h_simp[i+1]/h_simp[i];
		B=pow((h_simp[i]+h_simp[i+1]),2.0)/(h_simp[i]*h_simp[i+1]);
		C=2.0-h_simp[i]/h_simp[i+1];
		D=1.0/6*(h_simp[i]+h_simp[i+1]);

		yA=y_simp[i];
		yB=y_simp[i+1];
		yC=y_simp[i+2];

		out+=D*(A*yA+B*yB+C*yC);

		//printf("j=%d,out=%10.3e\n",j,out);
	}
	//exit(0);

	G_diff_k_sum=out;

}



void getSelfenergy() // 
{
	long ijk;

   	double *u_plus_old,*u_minus_old,*u_polym_old,*u_ctr_old;



   	u_plus_old=(double *)malloc(sizeof(double)*NxNyNz);
	u_minus_old=(double *)malloc(sizeof(double)*NxNyNz);
	u_polym_old=(double *)malloc(sizeof(double)*NxNyNz);
	u_ctr_old=(double *)malloc(sizeof(double)*NxNyNz);



	for(ijk=0;ijk<NxNyNz;ijk++)
	{
		u_plus_old[ijk]=u_plus[ijk];
		u_minus_old[ijk]=u_minus[ijk];
		u_polym_old[ijk]=u_polym[ijk];
		u_ctr_old[ijk]=u_ctr[ijk];
	}


	if(SelfEnergy_type==1)
    {
        	
        for(ijk=0;ijk<NxNyNz;ijk++)
       	{
       		kappa_sq[ijk]=(Z_plus_sq*rho_elec_plus[ijk]+Z_minus_sq*rho_elec_minus[ijk]+Z_polym_sq*rho_elec_polym[ijk]+Z_ctr_sq*rho_elec_ctr[ijk])/eps_prof[ijk];
       		kappa[ijk]=sqrt(kappa_sq[ijk]);
       	}


       	get_u_Short();  //short term self energy
 
 		
        if(SelfEnergy_long==1)
        {
        	if(iter==1||iter%Step_u_L==0)  // long term self energy
        	{
        		printf("************* Long range self-energy enters *************\n");

        		if(Dim_Morphology==3)get_u_Long_3D();
        		if(Dim_Morphology==2)get_u_Long_2D();
        		if(Dim_Morphology==1)get_u_Long_1D();
        	}
        }




        for(ijk=0;ijk<NxNyNz;ijk++)
		{
			u_plus[ijk]=u_plus_S[ijk]+u_plus_L[ijk];
			u_minus[ijk]=u_minus_S[ijk]+u_minus_L[ijk];
			u_polym[ijk]=u_polym_S[ijk]+u_polym_L[ijk];
			u_ctr[ijk]=u_ctr_S[ijk]+u_ctr_L[ijk];
		}


	    for(ijk=0;ijk<NxNyNz;ijk++)
		{
			u_plus[ijk]=wopt_u*u_plus[ijk]+(1.0-wopt_u)*u_plus_old[ijk];
			u_minus[ijk]=wopt_u*u_minus[ijk]+(1.0-wopt_u)*u_minus_old[ijk];
			u_polym[ijk]=wopt_u*u_polym[ijk]+(1.0-wopt_u)*u_polym_old[ijk];
			u_ctr[ijk]=wopt_u*u_ctr[ijk]+(1.0-wopt_u)*u_ctr_old[ijk];
		}

    }
    else if(SelfEnergy_type==0)
    {

       	for(ijk=0;ijk<NxNyNz;ijk++)
       	{
       		u_plus[ijk]=0.0;
       		u_minus[ijk]=0.0;
       		u_polym[ijk]=0.0;
       		u_ctr[ijk]=0.0;
       	}

    }


    free(u_plus_old);
    free(u_minus_old);
    free(u_polym_old);
    free(u_ctr_old);

}





void get_u_Short()  // point-charge green func by analytical result //
{
	int i,j,k;
	long ijk;


    //////////////////////////// short term self energy ////////////////////////////
    for(ijk=0;ijk<NxNyNz;ijk++)
    {

	   	a_kap_Pi=a_plus*kappa[ijk]/Pi_sqrt;
    	//i_Erf=(int)(a_kap_Pi/dx_Erf);

	    u_plus_S[ijk]=1.0/a_plus;   // Born term //
	    u_plus_S[ijk]-=kappa[ijk]*exp(a_kap_Pi*a_kap_Pi)*erfc(a_kap_Pi);  // correlation term //
	   	u_plus_S[ijk]*=Z_plus_sq/eps_r_prof[ijk]*u_scale;


	   	a_kap_Pi=a_minus*kappa[ijk]/Pi_sqrt;
	   	//i_Erf=(int)(a_kap_Pi/dx_Erf);

	   	u_minus_S[ijk]=1.0/a_minus;   // Born term //
    	u_minus_S[ijk]-=kappa[ijk]*exp(a_kap_Pi*a_kap_Pi)*erfc(a_kap_Pi);  // correlation term //
	    u_minus_S[ijk]*=Z_minus_sq/eps_r_prof[ijk]*u_scale;


	    a_kap_Pi=a_polym*kappa[ijk]/Pi_sqrt;
	   	//i_Erf=(int)(a_kap_Pi/dx_Erf);

	   	u_polym_S[ijk]=1.0/a_polym;   // Born term //
    	u_polym_S[ijk]-=kappa[ijk]*exp(a_kap_Pi*a_kap_Pi)*erfc(a_kap_Pi);  // correlation term //
	    u_polym_S[ijk]*=Z_polym_sq/eps_r_prof[ijk]*u_scale;


	    a_kap_Pi=a_ctr*kappa[ijk]/Pi_sqrt;
	   	//i_Erf=(int)(a_kap_Pi/dx_Erf);

	   	u_ctr_S[ijk]=1.0/a_ctr;   // Born term //
    	u_ctr_S[ijk]-=kappa[ijk]*exp(a_kap_Pi*a_kap_Pi)*erfc(a_kap_Pi);  // correlation term //
	    u_ctr_S[ijk]*=Z_ctr_sq/eps_r_prof[ijk]*u_scale;

    }

}




/*
void get_u_Short()  // point-charge green func in k-space //
{
	long ijk;


	double a_plus_Pi,a_minus_Pi,a_polym_Pi,a_ctr_Pi;

	int k;
	int k_N;
	double k_delt,k_Max;
	double *k_sq;
	double *hk_sq;


	a_plus_Pi=0.5*a_plus*a_plus/M_PI;
	a_minus_Pi=0.5*a_minus*a_minus/M_PI;
	a_polym_Pi=0.5*a_polym*a_polym/M_PI;
	a_ctr_Pi=0.5*a_ctr*a_ctr/M_PI;





	k_delt=0.4;
	k_Max=2.0*sqrt(2.0*M_PI)/0.15;

	k_N=(int)(k_Max/k_delt)+1; //printf("k_Max=%10.3e,k_N=%d\n",k_Max,k_N);


	k_sq=(double *)malloc(sizeof(double)*k_N);
	hk_sq=(double *)malloc(sizeof(double)*k_N);

	for(k=0;k<k_N;k++)
	{
		k_sq[k]=k*k_delt;
		k_sq[k]=k_sq[k]*k_sq[k];
	}




    //////////////////////////// short term self energy ////////////////////////////
    for(k=0;k<k_N;k++)
	{
		hk_sq[k]=exp(-a_plus_Pi*k_sq[k]*2.0);
	}

	for(ijk=0;ijk<NxNyNz;ijk++)
    {
    	u_plus_S[ijk]=0.0;
    	for(k=0;k<k_N;k++)
	   	{
	   		u_plus_S[ijk]+=k_sq[k]*hk_sq[k]/(k_sq[k]+kappa_sq[ijk]);
	   	}
	   	u_plus_S[ijk]*=Z_plus_sq*k_delt/(eps_prof[ijk]*4.0*M_PI*M_PI);

    }




    for(k=0;k<k_N;k++)
	{
		hk_sq[k]=exp(-a_minus_Pi*k_sq[k]*2.0);
	}

	for(ijk=0;ijk<NxNyNz;ijk++)
    {
    	u_minus_S[ijk]=0.0;
    	for(k=0;k<k_N;k++)
	   	{
	   		u_minus_S[ijk]+=k_sq[k]*hk_sq[k]/(k_sq[k]+kappa_sq[ijk]);
	   	}
	   	u_minus_S[ijk]*=Z_minus_sq*k_delt/(eps_prof[ijk]*4.0*M_PI*M_PI);

    }



    for(k=0;k<k_N;k++)
	{
		hk_sq[k]=exp(-a_polym_Pi*k_sq[k]*2.0);
	}

	for(ijk=0;ijk<NxNyNz;ijk++)
    {
    	u_polym_S[ijk]=0.0;
    	for(k=0;k<k_N;k++)
	   	{
	   		u_polym_S[ijk]+=k_sq[k]*hk_sq[k]/(k_sq[k]+kappa_sq[ijk]);
	   	}
	   	u_polym_S[ijk]*=Z_polym_sq*k_delt/(eps_prof[ijk]*4.0*M_PI*M_PI);

    }



    for(k=0;k<k_N;k++)
	{
		hk_sq[k]=exp(-a_ctr_Pi*k_sq[k]*2.0);
	}

	for(ijk=0;ijk<NxNyNz;ijk++)
    {
    	u_ctr_S[ijk]=0.0;
    	for(k=0;k<k_N;k++)
	   	{
	   		u_ctr_S[ijk]+=k_sq[k]*hk_sq[k]/(k_sq[k]+kappa_sq[ijk]);
	   	}
	   	u_ctr_S[ijk]*=Z_ctr_sq*k_delt/(eps_prof[ijk]*4.0*M_PI*M_PI);

    }



    free(k_sq);
    free(hk_sq);

}
*/




/*
void get_u_Short()  // complete green func in k-space //
{
	long ijk;


	double a_plus_Pi,a_minus_Pi,a_polym_Pi,a_ctr_Pi;

	int k;
	int k_N;
	double k_delt,k_Max;
	double *k_sq;
	double *hk_plus_sq,*hk_minus_sq,*hk_polym_sq,*hk_ctr_sq;
	double hk_kappa_sq;


	a_plus_Pi=0.5*a_plus*a_plus/M_PI;
	a_minus_Pi=0.5*a_minus*a_minus/M_PI;
	a_polym_Pi=0.5*a_polym*a_polym/M_PI;
	a_ctr_Pi=0.5*a_ctr*a_ctr/M_PI;



	k_delt=0.4;
	k_Max=2.0*sqrt(2.0*M_PI)/0.15;

	k_N=(int)(k_Max/k_delt)+1; //printf("k_Max=%10.3e,k_N=%d\n",k_Max,k_N);


	k_sq=(double *)malloc(sizeof(double)*k_N);
	hk_plus_sq=(double *)malloc(sizeof(double)*k_N);
	hk_minus_sq=(double *)malloc(sizeof(double)*k_N);
	hk_polym_sq=(double *)malloc(sizeof(double)*k_N);
	hk_ctr_sq=(double *)malloc(sizeof(double)*k_N);

	for(k=0;k<k_N;k++)
	{
		k_sq[k]=k*k_delt;
		k_sq[k]=k_sq[k]*k_sq[k];

		hk_plus_sq[k]=exp(-a_plus_Pi*k_sq[k]*2.0);
		hk_minus_sq[k]=exp(-a_minus_Pi*k_sq[k]*2.0);
		hk_polym_sq[k]=exp(-a_polym_Pi*k_sq[k]*2.0);
		hk_ctr_sq[k]=exp(-a_ctr_Pi*k_sq[k]*2.0);
	}




    //////////////////////////// short term self energy ////////////////////////////
	for(ijk=0;ijk<NxNyNz;ijk++)
    {
    	u_plus_S[ijk]=0.0;
    	u_minus_S[ijk]=0.0;
    	u_polym_S[ijk]=0.0;
    	u_ctr_S[ijk]=0.0;

    	for(k=0;k<k_N;k++)
	   	{
	   		hk_kappa_sq=(Z_plus_sq*rho_elec_plus[ijk]*hk_plus_sq[k]+Z_minus_sq*rho_elec_minus[ijk]*hk_minus_sq[k]
	   			+Z_polym_sq*rho_elec_polym[ijk]*hk_polym_sq[k]+Z_ctr_sq*rho_elec_ctr[ijk]*hk_ctr_sq[k])/eps_prof[ijk];

	   		u_plus_S[ijk]+=k_sq[k]*hk_plus_sq[k]/(k_sq[k]+hk_kappa_sq);
	   		u_minus_S[ijk]+=k_sq[k]*hk_minus_sq[k]/(k_sq[k]+hk_kappa_sq);
	   		u_polym_S[ijk]+=k_sq[k]*hk_polym_sq[k]/(k_sq[k]+hk_kappa_sq);
	   		u_ctr_S[ijk]+=k_sq[k]*hk_ctr_sq[k]/(k_sq[k]+hk_kappa_sq);
	   	}
	   	u_plus_S[ijk]*=Z_plus_sq*k_delt/(eps_prof[ijk]*4.0*M_PI*M_PI);
	   	u_minus_S[ijk]*=Z_minus_sq*k_delt/(eps_prof[ijk]*4.0*M_PI*M_PI);
	   	u_polym_S[ijk]*=Z_polym_sq*k_delt/(eps_prof[ijk]*4.0*M_PI*M_PI);
	   	u_ctr_S[ijk]*=Z_ctr_sq*k_delt/(eps_prof[ijk]*4.0*M_PI*M_PI);

    }



    free(k_sq);
    free(hk_plus_sq);
    free(hk_minus_sq);
    free(hk_polym_sq);
    free(hk_ctr_sq);

}
*/



void get_u_Long_3D()  // 3D refleting BC //
{
	int i,j,k;
	long ijk;
	int ijk_center;

	int i1,j1,k1;
	long ijk1;

	int i0,j0,k0;
	long ijk0;

	int i_shift,j_shift,k_shift;

	double *dx_sq_kappa0;

	double *dx_sq_kappa,*eps_G,*func_in,*func_out;


	double G_diff;



	dx_sq_kappa0=(double *)malloc(sizeof(double)*NxNyNz); // in the original coordainate //

	dx_sq_kappa=(double *)malloc(sizeof(double)*NxNyNz_Green);  // in the new GreenFunc coordinate //
	eps_G=(double *)malloc(sizeof(double)*NxNyNz_Green);

	func_in=(double *)malloc(sizeof(double)*NxNyNz_Green);
	func_out=(double *)malloc(sizeof(double)*NxNyNz_Green);



	ijk_center=(Nz_Green_half*Ny_Green+Ny_Green_half)*Nx_Green+Nx_Green_half;  // center in the new GreenFunc coordinate //



	for(ijk=0;ijk<NxNyNz;ijk++)
	{
		dx_sq_kappa0[ijk]=dx_sq*kappa_sq[ijk];
	}


	//for(k1=7;k1<=7;k1++)for(j1=7;j1<=7;j1++)for(i1=25;i1<=25;i1++)  // check //
	//for(k1=1;k1<Nz-1;k1++)for(j1=1;j1<Ny-1;j1++)for(i1=1;i1<Nx-1;i1++)  // cut off two ends each axis //
	for(k1=0;k1<Nz;k1++)for(j1=0;j1<Ny;j1++)for(i1=0;i1<Nx;i1++)
	{

		ijk1=(long)((k1*Ny+j1)*Nx+i1);

		for(ijk=0;ijk<NxNyNz_Green;ijk++)
		{
			func_in[ijk]=0.0;
		}
		func_in[ijk_center]=-dx_sq/eps_prof[ijk1]/dxyz;  // Delta function point //


		i_shift=Nx_Green_half-i1;
		j_shift=Ny_Green_half-j1;
		k_shift=Nz_Green_half-k1;



		//////////////////// G(r',r) /////////////////
		for(ijk=0;ijk<NxNyNz_Green;ijk++)
		{
			func_out[ijk]=f_Green[ijk1][ijk];
		}


		for(k=0;k<Nz_Green;k++)  // global kappa //
		{
			k0=k-k_shift;

			if(k0<0)  // to be improved here //
			{
				k0=-k0;
			}
			if(k0>Nz-1)
			{
				k0=Nz2-2-k0;
			}

			for(j=0;j<Ny_Green;j++)
			{
				j0=j-j_shift;

				if(j0<0)  // to be improved here //
				{
					j0=-j0;
				}
				if(j0>Ny-1)
				{
					j0=Ny2-2-j0;
				}

				for(i=0;i<Nx_Green;i++)
				{
					i0=i-i_shift;

					if(i0<0)  // to be improved here //
					{
						i0=-i0;
					}
					if(i0>Nx-1)
					{
						i0=Nx2-2-i0;
					}

					ijk0=(long)((k0*Ny+j0)*Nx+i0);

					ijk=(long)((k*Ny_Green+j)*Nx_Green+i);

					dx_sq_kappa[ijk]=dx_sq_kappa0[ijk0];

					eps_G[ijk]=eps_prof[ijk0];

				}

			}

		}

		solve_Green_ADI(Nx_Green,Ny_Green,Nz_Green,func_in,func_out,dx_sq_kappa,eps_G);

		for(ijk=0;ijk<NxNyNz_Green;ijk++)
		{
			f_Green[ijk1][ijk]=func_out[ijk];
		}

		G_diff=f_Green[ijk1][ijk_center];

			//printf("func_out_1st=%10.3e\n",func_out[ijk_center]);
		//////////////////////////////////////////////




		////////////////// G_S(r',r) /////////////////
		for(ijk=0;ijk<NxNyNz_Green;ijk++)
		{
			func_out[ijk]=f_Green0[ijk1][ijk];

			dx_sq_kappa[ijk]=dx_sq_kappa0[ijk1];  // local kappa //

			eps_G[ijk]=eps_prof[ijk1];  // local eps //
		}


		solve_Green_ADI(Nx_Green,Ny_Green,Nz_Green,func_in,func_out,dx_sq_kappa,eps_G);

		for(ijk=0;ijk<NxNyNz_Green;ijk++)
		{
			f_Green0[ijk1][ijk]=func_out[ijk];
		}

		G_diff-=f_Green0[ijk1][ijk_center];

			/*
			FILE *fp=fopen("check_Green_ADI_x-axis.dat","w");
			for(i=0;i<Nx_Green;i++)
			{
				ijk=(long)((Nz_Green_half*Ny_Green+Ny_Green_half)*Nx_Green+i);
				fprintf(fp,"%d %10.4e\n",i,func_out[ijk]);
			}
			fclose(fp);

			fp=fopen("check_Green_ADI_y-axis.dat","w");
			for(j=0;j<Ny_Green;j++)
			{
				ijk=(long)((Nz_Green_half*Ny_Green+j)*Nx_Green+Nx_Green_half);
				fprintf(fp,"%d %10.4e\n",j,func_out[ijk]);
			}
			fclose(fp);
			//exit(0);

			printf("func_out_2nd=%10.3e\n",func_out[ijk_center]);
			printf("G_diff=%10.3e\n",G_diff);exit(0); // check //
			*/
		//////////////////////////////////////////////


		u_plus_L[ijk1]=(0.5*Z_plus_sq)*G_diff;
        u_minus_L[ijk1]=(0.5*Z_minus_sq)*G_diff;
        u_polym_L[ijk1]=(0.5*Z_polym_sq)*G_diff;
        u_ctr_L[ijk1]=(0.5*Z_ctr_sq)*G_diff;

	}




	free(dx_sq_kappa0);
	free(dx_sq_kappa);
	free(eps_G);

	free(func_in);
	free(func_out);

}





void get_u_Long_2D()  // 2D refleting BC //
{
	int i,j,k;
	long ijk;
	int ijk_center;

	int i1,j1,k1;
	long ijk1;

	int i0,j0,k0;
	long ijk0;

	int i_shift,j_shift,k_shift;

	double *dx_sq_kappa0;

	double *dx_sq_kappa,*eps_G,*func_in,*func_out;


	double G_diff;



	dx_sq_kappa0=(double *)malloc(sizeof(double)*NxNyNz); // in the original coordainate //

	dx_sq_kappa=(double *)malloc(sizeof(double)*NxNyNz_Green);  // in the new GreenFunc coordinate //

	eps_G=(double *)malloc(sizeof(double)*NxNyNz_Green);

	func_in=(double *)malloc(sizeof(double)*NxNyNz_Green);
	func_out=(double *)malloc(sizeof(double)*NxNyNz_Green);



	ijk_center=(Nz_Green_half*Ny_Green+Ny_Green_half)*Nx_Green+Nx_Green_half;  // center in the new GreenFunc coordinate //



	for(ijk=0;ijk<NxNyNz;ijk++)
	{
		dx_sq_kappa0[ijk]=dx_sq*kappa_sq[ijk];
	}


	//for(k1=7;k1<=7;k1++)for(j1=7;j1<=7;j1++)for(i1=25;i1<=25;i1++)  // check //
	//for(k1=1;k1<Nz-1;k1++)for(j1=1;j1<Ny-1;j1++)for(i1=1;i1<Nx-1;i1++)  // cut off two ends each axis //
	for(k1=0;k1<Nz;k1++)for(j1=0;j1<Ny;j1++)for(i1=0;i1<Nx;i1++)
	{

		ijk1=(long)((k1*Ny+j1)*Nx+i1);

		for(ijk=0;ijk<NxNyNz_Green;ijk++)
		{
			func_in[ijk]=0.0;
		}
		func_in[ijk_center]=-dx_sq/eps_prof[ijk1]/dxyz;  // Delta function point //


		i_shift=Nx_Green_half-i1;
		j_shift=Ny_Green_half-j1;
		k_shift=Nz_Green_half-k1;



		//////////////////// G(r',r) /////////////////
		for(ijk=0;ijk<NxNyNz_Green;ijk++)
		{
			func_out[ijk]=f_Green[ijk1][ijk];
		}


		for(k=0;k<Nz_Green;k++)  // global kappa //
		{
			k0=0; // homogenous in z-direction //

			for(j=0;j<Ny_Green;j++)
			{
				j0=j-j_shift;

				if(j0<0)  // to be improved here //
				{
					j0=-j0;
				}
				if(j0>Ny-1)
				{
					j0=Ny2-2-j0;
				}

				for(i=0;i<Nx_Green;i++)
				{
					i0=i-i_shift;

					if(i0<0)  // to be improved here //
					{
						i0=-i0;
					}
					if(i0>Nx-1)
					{
						i0=Nx2-2-i0;
					}

					ijk0=(long)((k0*Ny+j0)*Nx+i0);

					ijk=(long)((k*Ny_Green+j)*Nx_Green+i);

					dx_sq_kappa[ijk]=dx_sq_kappa0[ijk0];

					eps_G[ijk]=eps_prof[ijk0];

				}

			}

		}

		solve_Green_ADI(Nx_Green,Ny_Green,Nz_Green,func_in,func_out,dx_sq_kappa,eps_G);

		for(ijk=0;ijk<NxNyNz_Green;ijk++)
		{
			f_Green[ijk1][ijk]=func_out[ijk];
		}

		G_diff=f_Green[ijk1][ijk_center];

			//printf("func_out_1st=%10.3e\n",func_out[ijk_center]);
		//////////////////////////////////////////////




		////////////////// G_S(r',r) /////////////////
		for(ijk=0;ijk<NxNyNz_Green;ijk++)
		{
			func_out[ijk]=f_Green0[ijk1][ijk];

			dx_sq_kappa[ijk]=dx_sq_kappa0[ijk1];  // local kappa //

			eps_G[ijk]=eps_prof[ijk1];  // local eps //
		}


		solve_Green_ADI(Nx_Green,Ny_Green,Nz_Green,func_in,func_out,dx_sq_kappa,eps_G);

		for(ijk=0;ijk<NxNyNz_Green;ijk++)
		{
			f_Green0[ijk1][ijk]=func_out[ijk];
		}

		G_diff-=f_Green0[ijk1][ijk_center];

			/*
			FILE *fp=fopen("check_Green_ADI_x-axis.dat","w");
			for(i=0;i<Nx_Green;i++)
			{
				ijk=(long)((Nz_Green_half*Ny_Green+Ny_Green_half)*Nx_Green+i);
				fprintf(fp,"%d %10.4e\n",i,func_out[ijk]);
			}
			fclose(fp);

			fp=fopen("check_Green_ADI_y-axis.dat","w");
			for(j=0;j<Ny_Green;j++)
			{
				ijk=(long)((Nz_Green_half*Ny_Green+j)*Nx_Green+Nx_Green_half);
				fprintf(fp,"%d %10.4e\n",j,func_out[ijk]);
			}
			fclose(fp);
			//exit(0);

			printf("func_out_2nd=%10.3e\n",func_out[ijk_center]);
			printf("G_diff=%10.3e\n",G_diff);exit(0); // check //
			*/
		//////////////////////////////////////////////


		u_plus_L[ijk1]=(0.5*Z_plus_sq)*G_diff;
        u_minus_L[ijk1]=(0.5*Z_minus_sq)*G_diff;
        u_polym_L[ijk1]=(0.5*Z_polym_sq)*G_diff;
        u_ctr_L[ijk1]=(0.5*Z_ctr_sq)*G_diff;

	}



	free(dx_sq_kappa0);
	free(dx_sq_kappa);

	free(eps_G);

	free(func_in);
	free(func_out);


}





void get_u_Long_1D()  // 1D refleting BC //
{
	int i,j,k;
	long ijk;
	int ijk_center;

	int i1,j1,k1;
	long ijk1;

	int i0,j0,k0;
	long ijk0;

	int i_shift,j_shift,k_shift;

	double *dx_sq_kappa0;

	double *dx_sq_kappa,*eps_G,*func_in,*func_out;


	double G_diff;



	dx_sq_kappa0=(double *)malloc(sizeof(double)*NxNyNz); // in the original coordainate //

	dx_sq_kappa=(double *)malloc(sizeof(double)*NxNyNz_Green);  // in the new GreenFunc coordinate //

	eps_G=(double *)malloc(sizeof(double)*NxNyNz_Green);

	func_in=(double *)malloc(sizeof(double)*NxNyNz_Green);
	func_out=(double *)malloc(sizeof(double)*NxNyNz_Green);



	ijk_center=(Nz_Green_half*Ny_Green+Ny_Green_half)*Nx_Green+Nx_Green_half;  // center in the new GreenFunc coordinate //



	for(ijk=0;ijk<NxNyNz;ijk++)
	{
		dx_sq_kappa0[ijk]=dx_sq*kappa_sq[ijk];
	}


	//for(k1=7;k1<=7;k1++)for(j1=7;j1<=7;j1++)for(i1=25;i1<=25;i1++)  // check //
	//for(k1=1;k1<Nz-1;k1++)for(j1=1;j1<Ny-1;j1++)for(i1=1;i1<Nx-1;i1++)  // cut off two ends each axis //
	for(k1=0;k1<Nz;k1++)for(j1=0;j1<Ny;j1++)for(i1=0;i1<Nx;i1++)
	{

		ijk1=(long)((k1*Ny+j1)*Nx+i1);

		for(ijk=0;ijk<NxNyNz_Green;ijk++)
		{
			func_in[ijk]=0.0;
		}
		func_in[ijk_center]=-dx_sq/eps_prof[ijk1]/dxyz;  // Delta function point //


		i_shift=Nx_Green_half-i1;
		j_shift=Ny_Green_half-j1;
		k_shift=Nz_Green_half-k1;



		//////////////////// G(r',r) /////////////////
		for(ijk=0;ijk<NxNyNz_Green;ijk++)
		{
			func_out[ijk]=f_Green[ijk1][ijk];
		}


		for(k=0;k<Nz_Green;k++)  // global kappa //
		{
			k0=0; // homogenous in z-direction //

			for(j=0;j<Ny_Green;j++)
			{
				j0=0; // homogenous in y-direction //

				for(i=0;i<Nx_Green;i++)
				{
					i0=i-i_shift;

					if(i0<0)  // to be improved here //
					{
						i0=-i0;
					}
					if(i0>Nx-1)
					{
						i0=Nx2-2-i0;
					}

					ijk0=(long)((k0*Ny+j0)*Nx+i0);

					ijk=(long)((k*Ny_Green+j)*Nx_Green+i);

					dx_sq_kappa[ijk]=dx_sq_kappa0[ijk0];

					eps_G[ijk]=eps_prof[ijk0];

				}

			}

		}

		solve_Green_ADI(Nx_Green,Ny_Green,Nz_Green,func_in,func_out,dx_sq_kappa,eps_G);

		for(ijk=0;ijk<NxNyNz_Green;ijk++)
		{
			f_Green[ijk1][ijk]=func_out[ijk];
		}

		G_diff=f_Green[ijk1][ijk_center];

			//printf("func_out_1st=%10.3e\n",func_out[ijk_center]);
		//////////////////////////////////////////////




		////////////////// G_S(r',r) /////////////////
		for(ijk=0;ijk<NxNyNz_Green;ijk++)
		{
			func_out[ijk]=f_Green0[ijk1][ijk];

			dx_sq_kappa[ijk]=dx_sq_kappa0[ijk1];  // local kappa //

			eps_G[ijk]=eps_prof[ijk1];  // local eps //
		}


		solve_Green_ADI(Nx_Green,Ny_Green,Nz_Green,func_in,func_out,dx_sq_kappa,eps_G);

		for(ijk=0;ijk<NxNyNz_Green;ijk++)
		{
			f_Green0[ijk1][ijk]=func_out[ijk];
		}

		G_diff-=f_Green0[ijk1][ijk_center];

			/*
			FILE *fp=fopen("check_Green_ADI_x-axis.dat","w");
			for(i=0;i<Nx_Green;i++)
			{
				ijk=(long)((Nz_Green_half*Ny_Green+Ny_Green_half)*Nx_Green+i);
				fprintf(fp,"%d %10.4e\n",i,func_out[ijk]);
			}
			fclose(fp);

			fp=fopen("check_Green_ADI_y-axis.dat","w");
			for(j=0;j<Ny_Green;j++)
			{
				ijk=(long)((Nz_Green_half*Ny_Green+j)*Nx_Green+Nx_Green_half);
				fprintf(fp,"%d %10.4e\n",j,func_out[ijk]);
			}
			fclose(fp);
			//exit(0);

			printf("func_out_2nd=%10.3e\n",func_out[ijk_center]);
			printf("G_diff=%10.3e\n",G_diff);exit(0); // check //
			*/
		//////////////////////////////////////////////


		u_plus_L[ijk1]=(0.5*Z_plus_sq)*G_diff;
        u_minus_L[ijk1]=(0.5*Z_minus_sq)*G_diff;
        u_polym_L[ijk1]=(0.5*Z_polym_sq)*G_diff;
        u_ctr_L[ijk1]=(0.5*Z_ctr_sq)*G_diff;

	}

			/*
			FILE *fp=fopen("check_u_long.dat","w");
			for(k=0;k<Nz;k++)for(j=0;j<Ny;j++)for(i=0;i<Nx;i++)
			{
				ijk=(long)((k*Ny+j)*Nx+i);
				fprintf(fp,"%d %d %d %10.4e\n",i,j,k,u_polym_L[ijk]);
			}
			fclose(fp);exit(0);
			*/



	free(dx_sq_kappa0);
	free(dx_sq_kappa);

	free(eps_G);

	free(func_in);
	free(func_out);


}





void solve_Green_ADI(int nx,int ny,int nz,double *f_in,double *f_out,double *kappa_term,double *eps_term)
{
	int i, j, k;
    long ijk;
    long ijk_i1,ijk_i2;
    long ijk_j1,ijk_j2;
    long ijk_k1,ijk_k2;

    double V_out_x1,V_out_x2;
    double V_out_y1,V_out_y2;
    double V_out_z1,V_out_z2;


    double **Aij,*V_out,*V_in;
    double *V_out_zero,*V_out_onethird,*V_out_twothirds,*V_out_one;

    double *delt_eps_x,*delt_eps_y,*delt_eps_z;


    int it;

    int nxnynz;



    nxnynz=nx*ny*nz;



    V_out_zero = (double *)malloc(sizeof(double)*nxnynz);
    V_out_onethird = (double *)malloc(sizeof(double)*nxnynz);
    V_out_twothirds = (double *)malloc(sizeof(double)*nxnynz);
    V_out_one = (double *)malloc(sizeof(double)*nxnynz);

    delt_eps_x = (double *)malloc(sizeof(double)*nxnynz);
    delt_eps_y = (double *)malloc(sizeof(double)*nxnynz);
    delt_eps_z = (double *)malloc(sizeof(double)*nxnynz);


    for(k=0;k<nz;k++)for(j=0;j<ny;j++)for(i=0;i<nx;i++)
	{

		ijk=(long)((k*ny+j)*nx+i);

		if(k>0&&k<nz-1)
		{
    		ijk_k1=(long)(((k-1)*ny+j)*nx+i);
    		ijk_k2=(long)(((k+1)*ny+j)*nx+i);

    		delt_eps_z[ijk]=0.25*(eps_term[ijk_k2]-eps_term[ijk_k1])/eps_term[ijk];
		}
		else
		{
			delt_eps_z[ijk]=0.0;
		}


		if(j>0&&j<ny-1)
		{
    		ijk_j1=(long)((k*ny+j-1)*nx+i);
    		ijk_j2=(long)((k*ny+j+1)*nx+i);

    		delt_eps_y[ijk]=0.25*(eps_term[ijk_j2]-eps_term[ijk_j1])/eps_term[ijk];
		}
		else
		{
			delt_eps_y[ijk]=0.0;
		}


		if(i>0&&i<nx-1)
		{
    		ijk_i1=(long)((k*ny+j)*nx+i-1);
	    	ijk_i2=(long)((k*ny+j)*nx+i+1);

    		delt_eps_x[ijk]=0.25*(eps_term[ijk_i2]-eps_term[ijk_i1])/eps_term[ijk];
		}
		else
		{
			delt_eps_x[ijk]=0.0;
		}

	}

		/*
		FILE *fp=fopen("check_delt_eps.dat","w");
		for(k=0;k<nz;k++)for(j=0;j<ny;j++)for(i=0;i<nx;i++)
		{
			ijk=(long)((k*ny+j)*nx+i);

			fprintf(fp,"%d %d %d %10.3e %10.3e %10.3e %10.3e\n",i,j,k,eps_term[ijk],delt_eps_x[ijk],delt_eps_y[ijk],delt_eps_z[ijk]);
		}
		fclose(fp);exit(0);
		*/




    for(it=0;it<MaxIT_Green_ADI;it++)
    {

 	   	for(ijk=0;ijk<nxnynz;ijk++)
    	{
			V_out_zero[ijk]=f_out[ijk];
    	}


		//  along y-direction //
		Aij = (double **)malloc(sizeof(double)*ny);
    	for(j=0;j<ny;j++)
    	{
        	Aij[j] = (double *)malloc(sizeof(double)*3);
    	}
    	V_out = (double *)malloc(sizeof(double)*ny);
    	V_in = (double *)malloc(sizeof(double)*ny);


    	for(k=0;k<nz;k++)for(i=0;i<nx;i++)
        {

        	Aij[0][1]=-1.0;Aij[0][2]=1.0;
    		for(j=1;j<ny-1;j++)
    		{
    			ijk=(long)((k*ny+j)*nx+i);

    			Aij[j][0]=dxdy*(1.0-delt_eps_y[ijk]);
    			Aij[j][1]=-(2.0*(1.0+dxdy+dxdz)+kappa_term[ijk]);
    			Aij[j][2]=dxdy*(1.0+delt_eps_y[ijk]);
    		}
    		Aij[ny-1][0]=-1.0;Aij[ny-1][1]=1.0;


    		V_in[0]=0.0;
    		for(j=1;j<ny-1;j++)
    		{
    			ijk=(long)((k*ny+j)*nx+i);

    			ijk_i1=(long)((k*ny+j)*nx+i-1);
    			ijk_i2=(long)((k*ny+j)*nx+i+1);

    			ijk_k1=(long)(((k-1)*ny+j)*nx+i);
    			ijk_k2=(long)(((k+1)*ny+j)*nx+i);

    			if(i==0)
    			{
    				V_out_x1=0.0; //V_out_zero[ijk_i2];
    			}
    			else
    			{
    				V_out_x1=V_out_zero[ijk_i1]*(1.0-delt_eps_x[ijk]);
    			}

    			if(i==nx-1)
    			{
    				V_out_x2=0.0; //V_out_zero[ijk_i1];
    			}
    			else
    			{
    				V_out_x2=V_out_zero[ijk_i2]*(1.0+delt_eps_x[ijk]);
    			}

    			if(k==0)
    			{
    				V_out_z1=0.0; //V_out_zero[ijk_k2];
    			}
    			else
    			{
    				V_out_z1=V_out_zero[ijk_k1]*(1.0-delt_eps_z[ijk]);
    			}

    			if(k==nz-1)
    			{
    				V_out_z2=0.0; //V_out_zero[ijk_k1];
    			}
    			else
    			{
    				V_out_z2=V_out_zero[ijk_k2]*(1.0+delt_eps_z[ijk]);
    			}


    			V_in[j]=f_in[ijk]-(V_out_x1+V_out_x2)-dxdz*(V_out_z1+V_out_z2);

    		}
    		V_in[ny-1]=0.0;

    		solve_eq_tridiag_1st(ny,V_in,V_out,Aij);



    		for(j=0;j<ny;j++)
    		{
    			ijk=(long)((k*ny+j)*nx+i);
    			V_out_onethird[ijk]=V_out[j];
    		}

        }

        free(V_out);
    	free(V_in);
    	for(j=0;j<ny;j++)
		{
			free(Aij[j]);
		}
		free(Aij);
		//  along y-direction over //




    	//  along x-direction //
    	Aij = (double **)malloc(sizeof(double)*nx);
    	for(i=0;i<nx;i++)
    	{
        	Aij[i] = (double *)malloc(sizeof(double)*3);
    	}
    	V_out = (double *)malloc(sizeof(double)*nx);
    	V_in = (double *)malloc(sizeof(double)*nx);


    	for(k=0;k<nz;k++)for(j=0;j<ny;j++)
        {

        	Aij[0][1]=-1.0;Aij[0][2]=1.0;
    		for(i=1;i<nx-1;i++)
    		{
    			ijk=(long)((k*ny+j)*nx+i);

    			Aij[i][0]=1.0*(1.0-delt_eps_x[ijk]);
    			Aij[i][1]=-(2.0*(1.0+dxdy+dxdz)+kappa_term[ijk]);
    			Aij[i][2]=1.0*(1.0+delt_eps_x[ijk]);
    		}
    		Aij[nx-1][0]=-1.0;Aij[nx-1][1]=1.0;


    		V_in[0]=0.0;
    		for(i=1;i<nx-1;i++)
    		{
    			ijk=(long)((k*ny+j)*nx+i);

    			ijk_j1=(long)((k*ny+j-1)*nx+i);
    			ijk_j2=(long)((k*ny+j+1)*nx+i);

    			ijk_k1=(long)(((k-1)*ny+j)*nx+i);
    			ijk_k2=(long)(((k+1)*ny+j)*nx+i);

    			if(j==0)
    			{
    				V_out_y1=0.0; //V_out_onethird[ijk_j2];
    			}
    			else
    			{
    				V_out_y1=V_out_onethird[ijk_j1]*(1.0-delt_eps_y[ijk]);
    			}

    			if(j==ny-1)
    			{
    				V_out_y2=0.0; //V_out_onethird[ijk_j1];
    			}
    			else
    			{
    				V_out_y2=V_out_onethird[ijk_j2]*(1.0+delt_eps_y[ijk]);
    			}

    			if(k==0)
    			{
    				V_out_z1=0.0; //V_out_onethird[ijk_k2];
    			}
    			else
    			{
    				V_out_z1=V_out_onethird[ijk_k1]*(1.0-delt_eps_z[ijk]);
    			}

    			if(k==nz-1)
    			{
    				V_out_z2=0.0; //V_out_onethird[ijk_k1];
    			}
    			else
    			{
    				V_out_z2=V_out_onethird[ijk_k2]*(1.0+delt_eps_z[ijk]);
    			}


    			V_in[i]=f_in[ijk]-dxdy*(V_out_y1+V_out_y2)-dxdz*(V_out_z1+V_out_z2);

    		}
    		V_in[nx-1]=0.0;

    		solve_eq_tridiag_1st(nx,V_in,V_out,Aij);



    		for(i=0;i<nx;i++)
    		{
    			ijk=(long)((k*ny+j)*nx+i);
    			V_out_twothirds[ijk]=V_out[i];
    		}

        }

        free(V_out);
    	free(V_in);
    	for(i=0;i<nx;i++)
		{
			free(Aij[i]);
		}
		free(Aij);
		//  along x-direction over //





		//  along z-direction //
		Aij = (double **)malloc(sizeof(double)*nz);
    	for(k=0;k<nz;k++)
    	{
        	Aij[k] = (double *)malloc(sizeof(double)*3);
    	}
    	V_out = (double *)malloc(sizeof(double)*nz);
    	V_in = (double *)malloc(sizeof(double)*nz);


    	for(j=0;j<ny;j++)for(i=0;i<nx;i++)
        {

        	Aij[0][1]=-1.0;Aij[0][2]=1.0;
    		for(k=1;k<nz-1;k++)
    		{
    			ijk=(long)((k*ny+j)*nx+i);

    			Aij[k][0]=dxdz*(1.0-delt_eps_z[ijk]);
    			Aij[k][1]=-(2.0*(1.0+dxdy+dxdz)+kappa_term[ijk]);
    			Aij[k][2]=dxdz*(1.0+delt_eps_z[ijk]);
    		}
    		Aij[nz-1][0]=-1.0;Aij[nz-1][1]=1.0;


    		V_in[0]=0.0;
    		for(k=1;k<nz-1;k++)
    		{
    			ijk=(long)((k*ny+j)*nx+i);

    			ijk_i1=(long)((k*ny+j)*nx+i-1);
    			ijk_i2=(long)((k*ny+j)*nx+i+1);

    			ijk_j1=(long)((k*ny+j-1)*nx+i);
    			ijk_j2=(long)((k*ny+j+1)*nx+i);

    			if(i==0)
    			{
    				V_out_x1=0.0; //V_out_twothirds[ijk_i2];
    			}
    			else
    			{
    				V_out_x1=V_out_twothirds[ijk_i1]*(1.0-delt_eps_x[ijk]);
    			}

    			if(i==nx-1)
    			{
    				V_out_x2=0.0; //V_out_twothirds[ijk_i1];
    			}
    			else
    			{
    				V_out_x2=V_out_twothirds[ijk_i2]*(1.0+delt_eps_x[ijk]);
    			}

    			if(j==0)
    			{
    				V_out_y1=0.0; //V_out_twothirds[ijk_j2];
    			}
    			else
    			{
    				V_out_y1=V_out_twothirds[ijk_j1]*(1.0-delt_eps_y[ijk]);
    			}

    			if(j==ny-1)
    			{
    				V_out_y2=0.0; //V_out_twothirds[ijk_j1];
    			}
    			else
    			{
    				V_out_y2=V_out_twothirds[ijk_j2]*(1.0+delt_eps_y[ijk]);
    			}


    			V_in[k]=f_in[ijk]-(V_out_x1+V_out_x2)-dxdy*(V_out_y1+V_out_y2);

    		}
    		V_in[nz-1]=0.0;

    		solve_eq_tridiag_1st(nz,V_in,V_out,Aij);


    		for(k=0;k<nz;k++)
    		{
    			ijk=(long)((k*ny+j)*nx+i);
    			V_out_one[ijk]=V_out[k];
    		}

        }

        free(V_out);
    	free(V_in);
    	for(k=0;k<nz;k++)
		{
			free(Aij[k]);
		}
		free(Aij);
		//  along z-direction over //



    	for(ijk=0;ijk<nxnynz;ijk++)
    	{
			f_out[ijk]=V_out_one[ijk];
    	}

    }





	free(V_out_zero);
    free(V_out_onethird);
    free(V_out_twothirds);
    free(V_out_one);

    free(delt_eps_x);
    free(delt_eps_y);
    free(delt_eps_z);

}





/*
void solve_Green_ADI(int nx,int ny,int nz,double *f_in,double *f_out,double *kappa_term)
{
	int i, j, k;
    long ijk;
    long ijk_i1,ijk_i2;
    long ijk_j1,ijk_j2;
    long ijk_k1,ijk_k2;

    double V_out_x1,V_out_x2;
    double V_out_y1,V_out_y2;
    double V_out_z1,V_out_z2;


    double **Aij,*V_out,*V_in;
    double *V_out_zero,*V_out_onethird,*V_out_twothirds,*V_out_one;

    int it;

    int nxnynz;



    nxnynz=nx*ny*nz;



    V_out_zero = (double *)malloc(sizeof(double)*nxnynz);
    V_out_onethird = (double *)malloc(sizeof(double)*nxnynz);
    V_out_twothirds = (double *)malloc(sizeof(double)*nxnynz);
    V_out_one = (double *)malloc(sizeof(double)*nxnynz);


    for(it=0;it<MaxIT_Green_ADI;it++)
    {

 	   	for(ijk=0;ijk<nxnynz;ijk++)
    	{
			V_out_zero[ijk]=f_out[ijk];
    	}


		//  along y-direction //
		Aij = (double **)malloc(sizeof(double)*ny);
    	for(j=0;j<ny;j++)
    	{
        	Aij[j] = (double *)malloc(sizeof(double)*3);
    	}
    	V_out = (double *)malloc(sizeof(double)*ny);
    	V_in = (double *)malloc(sizeof(double)*ny);


    	for(k=0;k<nz;k++)for(i=0;i<nx;i++)
        {

        	Aij[0][1]=-1.0;Aij[0][2]=1.0;
    		for(j=1;j<ny-1;j++)
    		{
    			ijk=(long)((k*ny+j)*nx+i);

    			Aij[j][0]=dxdy;
    			Aij[j][1]=-(2.0*(1.0+dxdy+dxdz)+kappa_term[ijk]);
    			Aij[j][2]=dxdy;
    		}
    		Aij[ny-1][0]=-1.0;Aij[ny-1][1]=1.0;


    		V_in[0]=0.0;
    		for(j=1;j<ny-1;j++)
    		{
    			ijk=(long)((k*ny+j)*nx+i);

    			ijk_i1=(long)((k*ny+j)*nx+i-1);
    			ijk_i2=(long)((k*ny+j)*nx+i+1);

    			ijk_k1=(long)(((k-1)*ny+j)*nx+i);
    			ijk_k2=(long)(((k+1)*ny+j)*nx+i);

    			if(i==0)
    			{
    				V_out_x1=0.0; //V_out_zero[ijk_i2];
    			}
    			else
    			{
    				V_out_x1=V_out_zero[ijk_i1];
    			}

    			if(i==nx-1)
    			{
    				V_out_x2=0.0; //V_out_zero[ijk_i1];
    			}
    			else
    			{
    				V_out_x2=V_out_zero[ijk_i2];
    			}

    			if(k==0)
    			{
    				V_out_z1=0.0; //V_out_zero[ijk_k2];
    			}
    			else
    			{
    				V_out_z1=V_out_zero[ijk_k1];
    			}

    			if(k==nz-1)
    			{
    				V_out_z2=0.0; //V_out_zero[ijk_k1];
    			}
    			else
    			{
    				V_out_z2=V_out_zero[ijk_k2];
    			}


    			V_in[j]=f_in[ijk]-(V_out_x1+V_out_x2)-dxdz*(V_out_z1+V_out_z2);

    		}
    		V_in[ny-1]=0.0;

    		solve_eq_tridiag_1st(ny,V_in,V_out,Aij);



    		for(j=0;j<ny;j++)
    		{
    			ijk=(long)((k*ny+j)*nx+i);
    			V_out_onethird[ijk]=V_out[j];
    		}

        }

        free(V_out);
    	free(V_in);
    	for(j=0;j<ny;j++)
		{
			free(Aij[j]);
		}
		free(Aij);
		//  along y-direction over //




    	//  along x-direction //
    	Aij = (double **)malloc(sizeof(double)*nx);
    	for(i=0;i<nx;i++)
    	{
        	Aij[i] = (double *)malloc(sizeof(double)*3);
    	}
    	V_out = (double *)malloc(sizeof(double)*nx);
    	V_in = (double *)malloc(sizeof(double)*nx);


    	for(k=0;k<nz;k++)for(j=0;j<ny;j++)
        {

        	Aij[0][1]=-1.0;Aij[0][2]=1.0;
    		for(i=1;i<nx-1;i++)
    		{
    			ijk=(long)((k*ny+j)*nx+i);

    			Aij[i][0]=1.0;
    			Aij[i][1]=-(2.0*(1.0+dxdy+dxdz)+kappa_term[ijk]);
    			Aij[i][2]=1.0;
    		}
    		Aij[nx-1][0]=-1.0;Aij[nx-1][1]=1.0;


    		V_in[0]=0.0;
    		for(i=1;i<nx-1;i++)
    		{
    			ijk=(long)((k*ny+j)*nx+i);

    			ijk_j1=(long)((k*ny+j-1)*nx+i);
    			ijk_j2=(long)((k*ny+j+1)*nx+i);

    			ijk_k1=(long)(((k-1)*ny+j)*nx+i);
    			ijk_k2=(long)(((k+1)*ny+j)*nx+i);

    			if(j==0)
    			{
    				V_out_y1=0.0; //V_out_onethird[ijk_j2];
    			}
    			else
    			{
    				V_out_y1=V_out_onethird[ijk_j1];
    			}

    			if(j==ny-1)
    			{
    				V_out_y2=0.0; //V_out_onethird[ijk_j1];
    			}
    			else
    			{
    				V_out_y2=V_out_onethird[ijk_j2];
    			}

    			if(k==0)
    			{
    				V_out_z1=0.0; //V_out_onethird[ijk_k2];
    			}
    			else
    			{
    				V_out_z1=V_out_onethird[ijk_k1];
    			}

    			if(k==nz-1)
    			{
    				V_out_z2=0.0; //V_out_onethird[ijk_k1];
    			}
    			else
    			{
    				V_out_z2=V_out_onethird[ijk_k2];
    			}


    			V_in[i]=f_in[ijk]-dxdy*(V_out_y1+V_out_y2)-dxdz*(V_out_z1+V_out_z2);

    		}
    		V_in[nx-1]=0.0;

    		solve_eq_tridiag_1st(nx,V_in,V_out,Aij);



    		for(i=0;i<nx;i++)
    		{
    			ijk=(long)((k*ny+j)*nx+i);
    			V_out_twothirds[ijk]=V_out[i];
    		}

        }

        free(V_out);
    	free(V_in);
    	for(i=0;i<nx;i++)
		{
			free(Aij[i]);
		}
		free(Aij);
		//  along x-direction over //





		//  along z-direction //
		Aij = (double **)malloc(sizeof(double)*nz);
    	for(k=0;k<nz;k++)
    	{
        	Aij[k] = (double *)malloc(sizeof(double)*3);
    	}
    	V_out = (double *)malloc(sizeof(double)*nz);
    	V_in = (double *)malloc(sizeof(double)*nz);


    	for(j=0;j<ny;j++)for(i=0;i<nx;i++)
        {

        	Aij[0][1]=-1.0;Aij[0][2]=1.0;
    		for(k=1;k<nz-1;k++)
    		{
    			ijk=(long)((k*ny+j)*nx+i);

    			Aij[k][0]=dxdz;
    			Aij[k][1]=-(2.0*(1.0+dxdy+dxdz)+kappa_term[ijk]);
    			Aij[k][2]=dxdz;
    		}
    		Aij[nz-1][0]=-1.0;Aij[nz-1][1]=1.0;


    		V_in[0]=0.0;
    		for(k=1;k<nz-1;k++)
    		{
    			ijk=(long)((k*ny+j)*nx+i);

    			ijk_i1=(long)((k*ny+j)*nx+i-1);
    			ijk_i2=(long)((k*ny+j)*nx+i+1);

    			ijk_j1=(long)((k*ny+j-1)*nx+i);
    			ijk_j2=(long)((k*ny+j+1)*nx+i);

    			if(i==0)
    			{
    				V_out_x1=0.0; //V_out_twothirds[ijk_i2];
    			}
    			else
    			{
    				V_out_x1=V_out_twothirds[ijk_i1];
    			}

    			if(i==nx-1)
    			{
    				V_out_x2=0.0; //V_out_twothirds[ijk_i1];
    			}
    			else
    			{
    				V_out_x2=V_out_twothirds[ijk_i2];
    			}

    			if(j==0)
    			{
    				V_out_y1=0.0; //V_out_twothirds[ijk_j2];
    			}
    			else
    			{
    				V_out_y1=V_out_twothirds[ijk_j1];
    			}

    			if(j==ny-1)
    			{
    				V_out_y2=0.0; //V_out_twothirds[ijk_j1];
    			}
    			else
    			{
    				V_out_y2=V_out_twothirds[ijk_j2];
    			}


    			V_in[k]=f_in[ijk]-(V_out_x1+V_out_x2)-dxdy*(V_out_y1+V_out_y2);

    		}
    		V_in[nz-1]=0.0;

    		solve_eq_tridiag_1st(nz,V_in,V_out,Aij);


    		for(k=0;k<nz;k++)
    		{
    			ijk=(long)((k*ny+j)*nx+i);
    			V_out_one[ijk]=V_out[k];
    		}

        }

        free(V_out);
    	free(V_in);
    	for(k=0;k<nz;k++)
		{
			free(Aij[k]);
		}
		free(Aij);
		//  along z-direction over //



    	for(ijk=0;ijk<nxnynz;ijk++)
    	{
			f_out[ijk]=V_out_one[ijk];
    	}


    }



	free(V_out_zero);
    free(V_out_onethird);
    free(V_out_twothirds);
    free(V_out_one);

}
*/




void get_Free_elec_correl()
{
	int i,j,k;
	long ijk;


	int it,n_tau;
   	double delt_tau,*tau_charging;

   	double free_fixed_S,free_fixed_L;
   	double *free_charging_S,*free_charging_L;
   	double *f_cu;


   	n_tau=40;
   	delt_tau=1.0/n_tau;

   	tau_charging=(double *)malloc(sizeof(double)*n_tau);
   	for(it=0;it<n_tau;it++)
   	{
   		tau_charging[it]=it*delt_tau;
   	}

   	free_charging_S=(double *)malloc(sizeof(double)*n_tau);
   	free_charging_L=(double *)malloc(sizeof(double)*n_tau);
   	for(it=0;it<n_tau;it++)
   	{
   		free_charging_S[it]=0.0;
   		free_charging_L[it]=0.0;
   	}

   	f_cu=(double *)malloc(sizeof(double)*NxNyNz);
   	for(ijk=0;ijk<NxNyNz;ijk++)
   	{
   		f_cu[ijk]=0.0;
   	}



   	//&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&& find fixed term &&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&
   	for(ijk=0;ijk<NxNyNz;ijk++)
    {
    	kappa_sq[ijk]=(Z_plus_sq*rho_elec_plus[ijk]+Z_minus_sq*rho_elec_minus[ijk]+Z_polym_sq*rho_elec_polym[ijk]+Z_ctr_sq*rho_elec_ctr[ijk])/eps_prof[ijk];

       	kappa[ijk]=sqrt(kappa_sq[ijk]);
    }


   	//////////////////////////// short term self energy ////////////////////////////
    get_u_Short();  //short term self energy


    for(ijk=0;ijk<NxNyNz;ijk++)
    {
    	f_cu[ijk]=u_plus_S[ijk]*rho_elec_plus[ijk]+u_minus_S[ijk]*rho_elec_minus[ijk]
    	+u_polym_S[ijk]*rho_elec_polym[ijk]+u_ctr_S[ijk]*rho_elec_ctr[ijk];
    }


    free_fixed_S=0.0;
    for(ijk=0;ijk<NxNyNz;ijk++)
    {
       	free_fixed_S+=f_cu[ijk];
    }
    free_fixed_S*=integ_cons*v0;
   	///////////////////////// short term self energy over //////////////////////////



   	//////////////////////////// long term selfenergy (Green's function) ////////////////////////////
    if(iter>23&&SelfEnergy_long==1)
    {
        if(Dim_Morphology==3)get_u_Long_3D();
       	if(Dim_Morphology==2)get_u_Long_2D();
   		if(Dim_Morphology==1)get_u_Long_1D();


   		for(ijk=0;ijk<NxNyNz;ijk++)
    	{
    		f_cu[ijk]=u_plus_L[ijk]*rho_elec_plus[ijk]+u_minus_L[ijk]*rho_elec_minus[ijk]
    		+u_polym_L[ijk]*rho_elec_polym[ijk]+u_ctr_L[ijk]*rho_elec_ctr[ijk];
    	}


    	free_fixed_L=0.0;
        for(ijk=0;ijk<NxNyNz;ijk++)
   	   	{
   			free_fixed_L+=f_cu[ijk];
  	  	}
     	free_fixed_L*=integ_cons*v0; //printf("free_fixed_L=%10.4e\n",free_fixed_L);exit(0);
    }
   	///////////////////////// long term selfenergy (Green's function) over //////////////////////////


   	//&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&& find fixed term over &&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&





	//&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&& find charging term &&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&
	for(it=1;it<n_tau;it++)
	{
		for(ijk=0;ijk<NxNyNz;ijk++)
    	{
    		kappa_sq[ijk]=(Z_plus_sq*rho_elec_plus[ijk]+Z_minus_sq*rho_elec_minus[ijk]+Z_polym_sq*rho_elec_polym[ijk]+Z_ctr_sq*rho_elec_ctr[ijk])/eps_prof[ijk];
       		
    		kappa_sq[ijk]*=tau_charging[it];  // charging process //

       		kappa[ijk]=sqrt(kappa_sq[ijk]);
    	}



    	//////////////////////////// short term self energy ////////////////////////////
    	get_u_Short();  //short term self energy


    	for(ijk=0;ijk<NxNyNz;ijk++)
 	    {
  	  		f_cu[ijk]=u_plus_S[ijk]*rho_elec_plus[ijk]+u_minus_S[ijk]*rho_elec_minus[ijk]
    		+u_polym_S[ijk]*rho_elec_polym[ijk]+u_ctr_S[ijk]*rho_elec_ctr[ijk];
   	 	}


    	free_charging_S[it]=0.0;
    	for(ijk=0;ijk<NxNyNz;ijk++)
   		{
       		free_charging_S[it]+=f_cu[ijk];
    	}
    	free_charging_S[it]*=integ_cons*v0;
   		///////////////////////// short term self energy over //////////////////////////


 	  	//////////////////////////// long term selfenergy (Green's function) ////////////////////////////
    	if(iter>23&&SelfEnergy_long==1)
    	{
        	if(Dim_Morphology==3)get_u_Long_3D();
       		if(Dim_Morphology==2)get_u_Long_2D();
   			if(Dim_Morphology==1)get_u_Long_1D();


   			for(ijk=0;ijk<NxNyNz;ijk++)
    		{
    			f_cu[ijk]=u_plus_L[ijk]*rho_elec_plus[ijk]+u_minus_L[ijk]*rho_elec_minus[ijk]
    			+u_polym_L[ijk]*rho_elec_polym[ijk]+u_ctr_L[ijk]*rho_elec_ctr[ijk];
    		}


    		free_charging_L[it]=0.0;
        	for(ijk=0;ijk<NxNyNz;ijk++)
   	   		{
   				free_charging_L[it]+=f_cu[ijk];
  	  		}
     		free_charging_L[it]*=integ_cons*v0;

    	}
   		///////////////////////// long term selfenergy (Green's function) over //////////////////////////


    	printf("it_tau=%d over\n",it);
   		//printf("it_tau=%d over,tau_charging=%10.2e,free_S=%10.4e,free_L=%10.4e\n",it,tau_charging[it],free_charging_S[it],free_charging_L[it]);


	}


	//free_charging_S[0]=2.0*free_charging_S[1]-free_charging_S[2];  // linear extrapolation //
	parabolic_extrapolation(tau_charging[1],tau_charging[2],tau_charging[3],free_charging_S[1],free_charging_S[2],free_charging_S[3],tau_charging[0]);
	free_charging_S[0]=y_para_extrap;


	//free_charging_L[0]=2.0*free_charging_L[1]-free_charging_L[2];  // linear extrapolation //
	parabolic_extrapolation(tau_charging[1],tau_charging[2],tau_charging[3],free_charging_L[1],free_charging_L[2],free_charging_L[3],tau_charging[0]);
	free_charging_L[0]=y_para_extrap;


	/*
	FILE *fp=fopen("check_free_elec_correl.dat","w");
    for(it=0;it<n_tau;it++)
    {
        fprintf(fp,"%10.3e %10.5e %10.5e\n",tau_charging[it],free_charging_S[it],free_charging_L[it]);
    }
    fprintf(fp,"\n");
    fprintf(fp,"%10.3e %10.5e %10.5e\n",1.0,free_fixed_S,free_fixed_L);
	fclose(fp);exit(0);
	*/




	free_elec_correl_S=0.0;
    for(it=0;it<n_tau;it++)
    {
       	free_elec_correl_S+=free_charging_S[it];
    }
   	free_elec_correl_S*=delt_tau;
   	free_elec_correl_S-=free_fixed_S;


	if(iter>23&&SelfEnergy_long==1)
	{
		free_elec_correl_L=0.0;
    	for(it=0;it<n_tau;it++)
   		{
       		free_elec_correl_L+=free_charging_L[it];
   	 	}
   	 	free_elec_correl_L*=delt_tau;
   		free_elec_correl_L-=free_fixed_L;
	}
	//&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&& find charging term over &&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&



    free_elec_correl=free_elec_correl_S+free_elec_correl_L;




    free(tau_charging);
    free(free_charging_S);
    free(free_charging_L);

    free(f_cu);


}





void parabolic_extrapolation(double x1,double x2,double x3,double y1,double y2,double y3,double x)
{
	double a,b,c;
	double m11,m12,m21,m22;
	double n1,n2;
	double det,det_a,det_b;


	m11=x2*x2-x1*x1;m12=x2-x1;
	m21=x3*x3-x1*x1;m22=x3-x1;

	n1=y2-y1;
	n2=y3-y1;

	det=m11*m22-m21*m12;
	det_a=n1*m22-n2*m12;
	det_b=m11*n2-m21*n1;

	a=det_a/det;
	b=det_b/det;

	c=y1-a*x1*x1-b*x1;

	y_para_extrap=a*x*x+b*x+c;

	//printf("y_para_extrap=%10.4e\n",y_para_extrap);exit(0);

}
