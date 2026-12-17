#include<iostream>
#include<fstream>
#include<string>
#include<cmath>
#include<cstdio>
#include<iomanip>
#include<sys/timeb.h>
#include<time.h>
#include<cstdlib>
#include"determinant.h"
#include"wavefunc.h"
#include"myheader.h"
#include"read_gamess.h"
#include"ele_gen.h"
#include"setbasis.h"
#include"shared.h"
#include"wavefunc.h"
#include"maxsearch.h"
#include"setspin.h"
#include"dvms.h"
#include"nrutil.h"
#include"Voronoi.h"
#include"output.h"
#include"readfile.h"
#include"setmconf.h"
#include"permutation.h"
#include"symmetry.h"


using namespace std;

int frame=0,n_frame=1,timelength,trajectory;
int multi=0;
int multiV;
int nbasis, nels,nvels,tnels,counter,N,n_alpha,n_beta,facalpha,facbeta;
int seed=-4,mode,seedflag;
int **permalpha,**permbeta,*valence;
int fa,fb;
string molecule;
char fc;
char Vswap; //for multi_DVMS
double **c,**xi,*p,**cbeta,**distalpha,**distbeta;
double maxwavefunction;
struct basis_function *basis;
struct basis_info **para;
struct centre *nucleus;
struct evector *configmax,*configequil,*config1,*configextra;
struct evector **average,***coor,***multi_average;
int nconf,**civeca,**civecb;
double *ci;
int M;                //caberrian test
bool *exclude;
double **dismatrix;
int comb; 
struct connect *symm;
int al;

int main()
{
	int i,j,iter,n,k;
	double fret;
	struct evector swap;
	char act;
	ofstream fout;
	//double *averagedistance;
	//averagedistance=new double[timelength];

        cout<<"Please input the negative seed: "; cin>>seed;
	cout<<"Please input the timelength(1~2000), 0-default: "; cin>>timelength;
	if(timelength==0) timelength=1500;
	cout<<"Please input the trajectory amount(1~1000), 0-default: "; cin>>trajectory;
	if(trajectory==0) trajectory=500;
	cout<<"The simulation will run at "<<timelength<<"*"<<trajectory<<" scale."<<endl;
	cout<<"Please input the amount of atoms: "; cin>>N;
	cout<<"Please input the multipilicity: "; cin>>multi;
	cout<<"Please choose the calculation type, 1-RHF; 2-MCSCF; 3-UHF: "; cin>>mode;
	switch(mode){ case 1: read_gamess(); break; 
	              case 2: read_mcscfgamess(); break;
				  case 3: read_gamess(); break;}
	setbasis();
	setspin();
	cout<<"Active multi-configurational? (y/n)"; cin>>act;
	multiconf(act);
        cout<<"PLease input the amount of Voronoi(1-n): "; cin>>multiV;
        if(multiV>1) 	
        {
        cout<<"Multi_DVMS start from: 1. One Starter; 2. Multi Starters:"; cin>>al;
        cout<<"Need super swap? (y/n)"; cin>>Vswap;
        }
        struct timeb start;
        ftime(&start);
        //timestart=localtime(&start);
        

	tnels=3*nels;
	configequil=new evector[nels];
	config1=new evector[nels];
	configmax=new evector[nels];
	configextra=new evector[nels];
	p=new double[tnels];
	for(i=0;i<tnels;i++) p[i]=0.0;
	
	xi=new double*[tnels];
	for(i=0;i<tnels;i++) xi[i]=new double[tnels];
	for(i=0;i<tnels;i++)
	{	for(j=0;j<tnels;j++)
		{
			if(i==j) xi[i][j]=0.00001;
			else xi[i][j]=0.0;
		}
	}
    cout<<endl;
    cout<<"Coordinate of nucleus(Bohr):"<<endl;
	for(i=0;i<N;i++)
	{
		cout<<nucleus[i].name<<" "<<nucleus[i].r.x<<" "<<nucleus[i].r.y<<" "<<nucleus[i].r.z<<endl;
    }
	cout<<endl;
	do
	{
		cout<<"Electrons initial position set:"<<endl<<"1: random generation"<<endl<<"2: load from file"<<endl;
		cin>>k;
		switch(k)
		{ 
		case 1:
		        //for(i=0;i<nels;i++) ranevector(config1[i]);
                        ele_gen(config1);
			for(i=0;i<nels;i++){ p[i*3]=config1[i].x;p[i*3+1]=config1[i].y;p[i*3+2]=config1[i].z;}
			break;
		case 2:
			readfile(p,molecule);
			if(!readfile(p,molecule)) cout<<"File do not exist, please re-choose"<<endl;
			break;
		}
	}while(k!=1&&!readfile(p,molecule));
	cout<<"Initial positions of electrons:"<<endl;
	for(i=0;i<tnels;i++) {cout<<setw(16)<<p[i]<<" ";if((i+1)%3==0)cout<<endl;}
    //for(i=0;i<nels;i++)
	//{shift(config2[i],config1[i]);shift(configextra[i],config1[i]);}
    cout<<"Input 'y' to activate searching maximum, input 'n' to skip:";
	cin>>act;
	cout<<"Freeze core? (y/n) :"; cin>>fc; 
  int freeze;
  if(fc=='y')
  {cout<<"please input the number of frozen electrons(alpha=beta), default(0) is core electrons: ";
  cin>>freeze; 
  }
	if(act=='y') powell(p,xi,tnels,0.0000001,iter,fret,wavefunc);
	for(i=0;i<nels;i++)
	{
		configmax[i].x=p[i*3];
		configmax[i].y=p[i*3+1];
		configmax[i].z=p[i*3+2];
	}
	cout<<"Original wavefunction: "<<doofus(configmax)<<endl;
	for(i=0;i<n_alpha;i++) configmax[i].spin="alpha";
	for(i=n_alpha;i<nels;i++) configmax[i].spin="beta";
	                          
        int ca,cb;                            //set valence, core and label
	ca=0;cb=0;
	valence=new int[nels];
	setvalence(configmax,nucleus,ca,cb,act);   // find valence ele and move core to the end of each spin
        if(doofus(configmax)<0.0)                       // make sure the wavefuntion is positive
	{
		if(n_alpha>=n_beta) swap2electrons(configmax[0],configmax[1]);
		else swap2electrons(configmax[n_alpha],configmax[n_alpha+1]);
	}
        if(nels>4) for(i=0;i<nels;i++) configmax[i].label=i;
        else setvalence(configmax,nucleus,ca,cb,act);

	maxoutput(configmax,molecule);
	cout<<endl<<"Maxima: "<<doofus(configmax)<<endl;
	cout<<"Iterations: "<<iter<<endl;
	cout<<"Maximum coordinates:"<<endl;
	for(i=0;i<nels;i++) cout<<configmax[i].x<<"   "<<configmax[i].y<<"   "<<configmax[i].z<<endl;
	//gradient(configmax);
	double gap;
        cout<<"Please input the sizegap: "; cin>>gap;
        int sym;
        cout<<"Turn on symmetry? (1:on; 0:off) "; cin>>sym;
	if(sym==1) readsymmetry(comb);

        facalpha=1;facbeta=1;      
	if(fc=='y')                     // freeze core electrons in DVMS
	{ if(freeze>ca) {ca=freeze; cb=freeze; }
      fa=n_alpha-ca; fb=n_beta-cb; }
	else { fa=n_alpha;fb=n_beta; }

	for(i=1;i<=fa;i++) facalpha*=i;
	for(i=1;i<=fb;i++)  facbeta*=i;
	facalpha=facalpha/2; facbeta=facbeta/2;
	distalpha=new double*[multiV]; distbeta=new double*[multiV];
	for(i=0;i<multiV;i++)
	{ distalpha[i]=new double[facalpha]; distbeta[i]=new double[facbeta]; }
	permalpha=new int*[facalpha]; permbeta=new int*[facbeta];
	for(i=0;i<facalpha;i++) permalpha[i]=new int[fa];
	for(i=0;i<facbeta;i++) permbeta[i]=new int[fb];
	cout<<"Voronoi sites generating..."<<endl;
	if(nels>4) genV(configmax,permalpha,permbeta);
	cout<<"Voronoi sites generated"<<endl<<"DVMS processing..."<<endl;

        gettimeofday(&start,NULL);
	if(multiV==1)
	{
		for(seedflag=-1;seedflag>=-30;seedflag--) //only for basis project
		{
			seed=seedflag;
		average=new evector*[timelength+1];
		for(i=0;i<=timelength;i++) average[i]=new evector[nels];
		coor=new evector**[timelength+1];
		for(i=0;i<=timelength;i++) coor[i]=new evector*[trajectory];
		for(i=0;i<=timelength;i++) for(j=0;j<trajectory;j++) coor[i][j]=new evector[nels];
		
		dvms(configmax,gap,sym);                      // core dvms programme
		povray(molecule,coor,average,timelength,trajectory,nels);
		tra(molecule,average,timelength,0,nels);
                tra2(molecule,coor,trajectory,0,nels);
		lastaverage(molecule,average,timelength,0,nels);

		double *averagewave;                       // monitor the change of wavefunction in DVMS
		averagewave=new double[timelength+1];
		for(i=0;i<=timelength;i++) averagewave[i]=doofus(average[i]);
                string s2=molecule;
                const char *str=(s2.append(" wavefunction.csv")).c_str();
		fout.open(str);
		if(fout.is_open())
		{
			for(i=0;i<timelength;i++) fout<<averagewave[i]<<endl;
		}
		fout.close();
		cout<<"wavefunction curve: done."<<endl;//
		delete []averagewave;
		for(i=0;i<=timelength;i++)
		{ delete []average[i];
		for(j=0;j<trajectory;j++) delete []coor[i][j];}
		for(i=0;i<=timelength;i++) delete []coor[i];
		delete []coor; coor=NULL;
		delete []average; average=NULL;
		}
	}
        gettimeofday(&end,NULL);
        timer=1000000*(end.tv_sec-start.tv_sec)+end.tv_usec-start.tv_usec;
        cout<<timer<<endl;
	cout<<"Equilibrium state Searching: done"<<endl;

	delete []configmax;
	delete []configequil;
	delete []config1;
	delete []configextra;
	delete []nucleus;
	delete []basis;
	delete []p;
	for(i=0;i<tnels;i++) delete []xi[i];
	delete []xi;
	//delete []averagedistance;
	delete []valence;
	free_dvector(ci);
	free_imatrix(civeca,1,nconf,1,n_alpha);
	free_imatrix(civecb,1,nconf,1,n_beta);
  if(sym==1) releasesymm(symm);
	cout<<"This is the end"<<endl;


	//system("PAUSE");

	return 0;
}


