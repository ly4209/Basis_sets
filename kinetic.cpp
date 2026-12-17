#include<iostream>
#include<fstream>
#include<string>
#include<cmath>
#include<iomanip>
#include"determinant.h"
#include"chi.h"
#include"myheader.h"
#include"derivative.h"
#include"shared.h"
#include"kinetic.h"
#include"nrutil.h"
#include"setmconf.h"

using namespace std;

double kinetic2(int A, struct evector *R)
{
	int h,i,j,k=-2,corr;
	int *detindex,conf;
	double psi=0.0,R12;
	double deta=1.0, detb=1.0, b=1.0;
	double **S_alpha,**S_beta;
	
	S_alpha = dmatrix(1,n_alpha,1,n_alpha);
	S_beta = dmatrix(1,n_beta,1,n_beta);
	
	for(conf=0;conf<nconf;conf++)
	{
		for (h=0;h<n_alpha;h++)
		{
			for (j=0;j<n_alpha;j++)
			{
				if(A==j) S_alpha[h][j] = d2phi(civeca[conf][h],R[j]); 
				else S_alpha[h][j] = phi(civeca[conf][h],R[j]);
			}
		}
		for (h=0;h<n_beta;h++)
		{
			for (j=0;j<n_beta;j++)
			{
				if(A==j+n_alpha) S_beta[h][j] = d2phi(civecb[conf][h],R[j+n_alpha]);
				else S_beta[h][j] = phi(civecb[conf][h],R[j+n_alpha]);
			}
		}
		detindex=new int[n_alpha];
		deta=determinant(S_alpha,n_alpha,detindex);
		delete []detindex;

		detindex=new int[n_beta];
		detb=determinant(S_beta,n_beta,detindex);
		delete []detindex;
		psi += ci[conf]*deta*detb;
	}
	
	free_dmatrix(S_alpha,1,n_alpha,1,n_alpha);
	free_dmatrix(S_beta,1,n_beta,1,n_beta);
	//S_alpha=NULL; S_beta=NULL;
	return psi;
} 

void kinetic(struct evector *R,double *ke,int start,int end)
{
	int i;
	for(i=start;i<end;i++)
	{
		ke[i-start]=kinetic2(i,R);
	}
	return;
}

void KE(struct evector **R,int start,int end)
{
	int i,j,k;
	double wave;
	double *ke;
	double *aveke;
	double ee,en;
	ke=new double[end-start];
	aveke=new double[end-start];
	for(i=0;i<end-start;i++) aveke[i]=0.0;
	ee=0.0; en=0.0;
	ofstream out;
	string s=molecule;
	const char *mystr=s.append("-ke.dat").c_str();
	out.open(mystr,ios::app);
	for(i=0;i<trajectory;i++)
	{
		//for(i=0;i<end-start;i++) ke[i]=0.0;
		wave=doofus(R[i]);
		kinetic(R[i],ke,start,end);
		for(j=0;j<end-start;j++)
			aveke[j]+=ke[j]/wave/trajectory;
	}
	for(i=0;i<end-start;i++)
		out<<-0.5*aveke[i]<<",";
/*	// e-e repulsions
	for(j=0;j<nels-1;j++)
		for(k=j+1;k<nels;k++)
		{
			ee=0.0;
			for(i=0;i<trajectory;i++)
				ee+=1/vecsize(vecsub(R[i][j],R[i][k]))/trajectory;
			out<<ee<<","<<endl;
		} //order: ejk-ejk+1-ejk+2...ej+1k+2...
	// e-n energies
	for(j=0;j<nels;j++)
		for(k=0;k<N;k++)
		{
			en=0.0;
			for(i=0;i<trajectory;i++)
				en-=nucleus[k].charge/vecsize(vecsub(R[i][j],nucleus[k].r))/trajectory;
			out<<en;
		}//order: ejNk-ejNk+1....ej+1Nk.....
*/	out<<endl;
	out.close();
	delete []ke; ke=NULL;
	delete []aveke; aveke=NULL;
	return;
}

double d2gto(int x,int y,int z,double coe,double zeta,struct evector R)
{
	double R2;
	double v=0.0;
	R2=R.x*R.x+R.y*R.y+R.z*R.z;

	if(x==0&&y==0&&z==0) v=2.0*zeta*(2*zeta*R2-3.0);
    if(x==1&&y==0&&z==0) v=2.0*zeta*R.x*(2*zeta*R2-5.0);
    if(x==0&&y==1&&z==0) v=2.0*zeta*R.y*(2*zeta*R2-5.0);
	if(x==0&&y==0&&z==1) v=2.0*zeta*R.z*(2*zeta*R2-5.0);
	if(x==1&&y==1&&z==0) v=2.0*zeta*R.x*R.y*(2*zeta*R2-7.0);
	if(x==1&&y==0&&z==1) v=2.0*zeta*R.x*R.z*(2*zeta*R2-7.0);
	if(x==0&&y==1&&z==1) v=2.0*zeta*R.y*R.z*(2*zeta*R2-7.0);
	if(x==2&&y==0&&z==0) v=4.0*zeta*zeta*pow(R.x,4.0)+2.0*zeta*R.x*R.x*(2.0*zeta*R.y*R.y+2.0*zeta*R.z*R.z-7.0)+2.0;
	if(x==0&&y==2&&z==0) v=4.0*zeta*zeta*pow(R.y,4.0)+2.0*zeta*R.y*R.y*(2.0*zeta*R.x*R.x+2.0*zeta*R.z*R.z-7.0)+2.0;
	if(x==0&&y==0&&z==2) v=4.0*zeta*zeta*pow(R.z,4.0)+2.0*zeta*R.z*R.z*(2.0*zeta*R.y*R.y+2.0*zeta*R.x*R.x-7.0)+2.0;

	v=v*coe*exp(-zeta*R2);
	return v;
}

double d2chi(struct basis_function A, struct evector B)
{
	double v=0.0;
	struct evector R;
	double R2;
	
	R=vecsub(B,nucleus[(A).centre-1].r);
	R2=R.x*R.x+R.y*R.y+R.z*R.z;
	
	switch((A).number)
	{
	case 1: /*HYDROGEN*/
	switch((A).index)
		{
		case 1: /*core S function*/
		v = d2gto(0,0,0,0.214935,18.731137,R);
		v += d2gto(0,0,0,0.364571,2.825394,R);
		v += d2gto(0,0,0,0.415051,0.640122,R);
		return v;

		case 2: /*extravalence S function*/
		v = d2gto(0,0,0,0.181381,0.161278,R);
		return v;
		}
    case 2:  //Helium 
	switch((A).index)
		{
	    case 1: //valence S function 
		v=d2gto(0,0,0,0.441486,38.421634,R);
		v+=d2gto(0,0,0,0.693897,5.778030,R);
		v+=d2gto(0,0,0,0.664992,1.241774,R);
		return v;

		case 2: //extravalence S function 
		v=d2gto(0,0,0,0.287431,0.297964,R);
		return v;
		}
	case 3: //LITHIUM 
	switch((A).index)
		{
		case 1: //core S function 
		v = d2gto(0,0,0,0.194857,642.418915,R);
		v += d2gto(0,0,0,0.356504,96.798515,R);
		v += d2gto(0,0,0,0.561488,22.091121,R);
		v += d2gto(0,0,0,0.688363,6.201070,R);
		v += d2gto(0,0,0,0.549811,1.935118,R);
		v += d2gto(0,0,0,0.175506,0.636736,R);
		return v;

		case 2: //valence S function 
		v = d2gto(0,0,0,-0.047089,2.324918,R);
		v += d2gto(0,0,0,-0.096657,0.632430,R);
		v += d2gto(0,0,0,0.115179,0.079053,R);
		return v;

		case 3: //valence X function 
		v = d2gto(1,0,0,0.036590,2.324918,R);
		v += d2gto(1,0,0,0.113359,0.632430,R);
		v += d2gto(1,0,0,0.056486,0.079053,R);
		return v;

		case 4: //valence Y function 
		v = d2gto(0,1,0,0.036590,2.324918,R);
		v += d2gto(0,1,0,0.113359,0.632430,R);
		v += d2gto(0,1,0,0.056486,0.079053,R);
		v *= R.y;
		return v;

		case 5: //valence Z function 
		v = d2gto(0,0,1,0.036590,2.324918,R);
		v += d2gto(0,0,1,0.113359,0.632430,R);
		v += d2gto(0,0,1,0.056486,0.079053,R);
		return v;

		case 6: //extravalence S function 
		v = d2gto(0,0,0,0.058856,0.035962,R);
		return v;

		case 7: //extravalence X function 
		v = d2gto(1,0,0,0.022323,0.035962,R);
		return v;

		case 8: //extravalence Y function 
		v = d2gto(0,1,0,0.022323,0.035962,R);
		return v;

		case 9: //extravalence Z function 
		v = d2gto(0,0,1,0.022323,0.035962,R);
		return v;

		case 10: //XX function 
		v = d2gto(2,0,0,0.098449,0.2000000,R);
		return v;
		
		case 11: //YY function 
		v = d2gto(0,2,0,0.098449,0.2000000,R);
		return v;

		case 12: //ZZ function 
		v = d2gto(0,0,2,0.098449,0.2000000,R);
		return v;

		case 13: //XY function 
		v = d2gto(1,1,0,0.098449,0.2000000,R);
		return v;

		case 14: //XZ function 
		v = d2gto(1,0,1,0.098449,0.2000000,R);
		return v;

		case 15: //YZ function 
		v = d2gto(0,1,1,0.098449,0.2000000,R);
		return v;
		}


	case 4: //Beryllium 
	switch((A).index)
	{
	    case 1: //core S function 
		v=d2gto(0,0,0,0.293925,1264.585690,R);
		v+=d2gto(0,0,0,0.540949,189.936806,R);
		v+=d2gto(0,0,0,0.865152,43.159089,R);
		v+=d2gto(0,0,0,1.096463,12.098663,R);
		v+=d2gto(0,0,0,0.911268,3.806323,R);
		v+=d2gto(0,0,0,0.304500,1.272890,R);
		return v;

		case 2: //valence S function 
		v=d2gto(0,0,0,-0.191928,3.196463,R);
		v+=d2gto(0,0,0,-0.131538,0.747813,R);
		v+=d2gto(0,0,0,0.271705,0.219966,R);
		return v;

		case 3: //valence X function 
		v=d2gto(1,0,0,0.341045,3.196463,R);
		v+=d2gto(1,0,0,0.259261,0.747813,R);
		v+=d2gto(1,0,0,0.170487,0.219966,R);
		return v;

		case 4: //valence Y function 
        v=d2gto(0,1,0,0.341045,3.196463,R);
		v+=d2gto(0,1,0,0.259261,0.747813,R);
		v+=d2gto(0,1,0,0.170487,0.219966,R);
		return v;

		case 5: //valence Z function 
		v=d2gto(0,0,1,0.341045,3.196463,R);
		v+=d2gto(0,0,1,0.259261,0.747813,R);
		v+=d2gto(0,0,1,0.170487,0.219966,R);
		return v;

		case 6://extravalence S function 
		v=d2gto(0,0,0,0.109521,0.082310,R);
		return v;

		case 7: //extravalence X function 
		v=d2gto(1,0,0,0.062843,0.082310,R);
		return v;

        case 8: //extravalence Y function 
		v=d2gto(0,1,0,0.062843,0.082310,R);
		return v;

		case 9: //extravalence Z function 
		v=d2gto(0,0,1,0.062843,0.082310,R);
		return v;

		case 10: //XX function 
		v=d2gto(2,0,0,0.331142,0.400000,R);
		return v;

        case 11: //YY function 
		v=d2gto(0,2,0,0.331142,0.400000,R);
		return v;

		case 12: //ZZ function 
		v=d2gto(0,0,2,0.331142,0.400000,R);
		return v;

		case 13: //XY function 
		v=d2gto(1,1,0,0.331142,0.400000,R);
		return v;

		case 14: //XZ function 
		v=d2gto(1,0,1,0.331142,0.400000,R);
		return v;

		case 15: //YZ function 
		v=d2gto(0,1,1,0.331142,0.400000,R);
		return v;
	}


	case 5:     //Boron 
	switch((A).index)
	{
		case 1: //core S function 
		v = d2gto(0,0,0,0.408026,2068.3882250,R);
		v += d2gto(0,0,0,0.751576,310.649570,R);
		v += d2gto(0,0,0,1.208381,70.683033,R);
		v += d2gto(0,0,0,1.559450,19.861080,R);
		v += d2gto(0,0,0,1.323639,6.299305,R);
		v += d2gto(0,0,0,0.456207,2.127027,R);
		return v;

		case 2: //valence S function 
		v = d2gto(0,0,0,-0.297970,4.727941,R);
		v += d2gto(0,0,0,-0.106227,1.190338,R);
		v += d2gto(0,0,0,0.374105,0.359412,R);
		return v;

		case 3: //valence X function 
		v = d2gto(1,0,0,0.741324,4.727941,R);
		v += d2gto(1,0,0,0.545585,1.190338,R);
		v += d2gto(1,0,0,0.294908,0.359412,R);
		return v;

		case 4: //valence Y function 
		v = d2gto(0,1,0,0.741324,4.727941,R);
		v += d2gto(0,1,0,0.545585,1.190338,R);
		v += d2gto(0,1,0,0.294908,0.359412,R);
		return v;

		case 5: //valence Z function 
	    v = d2gto(0,0,1,0.741324,4.727941,R);
		v += d2gto(0,0,1,0.545585,1.190338,R);
		v += d2gto(0,0,1,0.294908,0.359412,R);
		return v;

		case 6: //extravalence S function 
		v = d2gto(0,0,0,0.151399,0.126751,R);
		return v;

		case 7: //extravalence X function 
		v = d2gto(1,0,0,0.107803,0.126751,R);
		return v;

		case 8: //extravalence Y function 
		v = d2gto(0,1,0,0.107803,0.126751,R);
		return v;

		case 9: //extravalence Z function 
		v = d2gto(0,0,1,0.107803,0.126751,R);
		return v;

		case 10: //XX function 
		v = d2gto(2,0,0,0.673247,0.600000,R);
		return v;
		
		case 11: //YY function 
		v = d2gto(0,2,0,0.673247,0.600000,R);
		return v;

		case 12: //ZZ function 
		v = d2gto(0,0,2,0.673247,0.600000,R);
		return v;

		case 13: //XY function 
		v = d2gto(1,1,0,0.673247,0.600000,R);
		return v;

		case 14: //XZ function 
		v = d2gto(1,0,1,0.673247,0.600000,R);
		return v;

		case 15: //YZ function 
		v = d2gto(1,0,1,0.673247,0.600000,R);
		return v;
	}

	case 8: /*OXYGEN*/
	switch((A).index)
		{
		case 1: /*core S function*/

		v = d2gto(0,0,0,0.831724,5484.671660,R);
		v += d2gto(0,0,0,1.530816,825.234946,R);
		v += d2gto(0,0,0,2.477149,188.046958,R);
		v += d2gto(0,0,0,3.256281,52.964500,R);
		v += d2gto(0,0,0,2.792893,16.897570,R);
		v += d2gto(0,0,0,0.954938,5.799635,R);
		return v;

		case 2: /*valence S function*/

		v = d2gto(0,0,0,-0.617934,15.539616,R);
		v += d2gto(0,0,0,-0.275721,3.599934,R);
		v += d2gto(0,0,0,0.814208,1.013762,R);
		return v;

		case 3: /*valence X function*/

		v = d2gto(1,0,0,3.116944,15.539616,R);
		v += d2gto(1,0,0,2.401438,3.599934,R);
		v += d2gto(1,0,0,1.054360,1.013762,R);
		return v;

		case 4: /*valence Y function*/
		v = d2gto(0,1,0,3.116944,15.539616,R);
		v += d2gto(0,1,0,2.401438,3.599934,R);
		v += d2gto(0,1,0,1.054360,1.013762,R);
		return v;

		case 5: /*valence Z function*/
		v = d2gto(0,0,1,3.116944,15.539616,R);
		v += d2gto(0,0,1,2.401438,3.599934,R);
		v += d2gto(0,0,1,1.054360,1.013762,R);
		return v;

		case 6: /*extravalence S function*/
		v = d2gto(0,0,0,0.266956,0.270006,R);
		return v;

		case 7: /*extravalence X function*/
		v = d2gto(1,0,0,0.277432,0.270006,R);
		return v;

		case 8: /*extravalence Y function*/
		v = d2gto(0,1,0,0.277432,0.270006,R);
		return v;

		case 9: /*extravalence Z function*/
		v = d2gto(0,0,1,0.277432,0.270006,R);
		return v;
		

		case 10: /*XX function*/
		v = d2gto(2,0,0,1.113825,0.800000,R);
		return v;
		
		case 11: /*YY function*/
		v = d2gto(0,2,0,1.113825,0.800000,R);
		return v;

		case 12: /*ZZ function*/
		v = d2gto(0,0,2,1.113825,0.800000,R);
		return v;

		case 13: /*XY function*/
		v = d2gto(1,1,0,1.113825,0.800000,R);
		return v;

		case 14: /*XZ function*/
		v = d2gto(1,0,1,1.113825,0.800000,R);
		return v;

		case 15: /*YZ function*/
		v = d2gto(0,1,1,1.113825,0.800000,R);
		return v;
		}

	break;
	}

	return v;
}

double d2phi(int A, struct evector B)
{
	double v = 0.0;
	int i;
	
	for(i=0;i<nbasis;i++)
	{
		v+=c[i][A]*d2chi(basis[i],B);
	}
	return v;
}


