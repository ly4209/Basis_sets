#include<iostream>
#include<fstream>
#include<string.h>
#include"nrutil.h"
#include"setmconf.h"
using namespace std;

void multiconf(char a)
{
	int i,j,h;
  int state;
  ofstream fout;
  fout.open("parameter.dat",ios::app);
	fout<<"Multi configuration: "<<a<<endl;
  if(a=='n')
	{
		nconf=1;
		ci=new double[nconf];
		for(i=0;i<nconf;i++) ci[i]=1.0;
		civeca=imatrix(1,nconf,1,n_alpha);
		civecb=imatrix(1,nconf,1,n_beta);
		for(i=0;i<nconf;i++)
		{
			for(j=0;j<n_alpha;j++) civeca[i][j]=j;
			for(j=0;j<n_beta;j++)  civecb[i][j]=j;
		}
	}
	else 
	{
    cout<<"Input the chosen state: "; cin>>state;
		cout<<"Input the amount of configurations: ";
		cin>>nconf;
    fout<<state<<" "<<nconf<<endl;
		string name;
		cout<<"Please input the MC log file name(e.g. mc_NO.log): ";
		cin>>name;
		int ncore,nact;
		//int nact=8;                     // number of active orbitals
		//int ncore=1;                    // number of core orbitals
		//nconf=12;                       // number of configurations
		ci=new double[nconf];
		civeca=imatrix(1,nconf,1,n_alpha);
		civecb=imatrix(1,nconf,1,n_beta);
		//char occ[20];
		string word,keyword;
		char *occ;
		ifstream in;
		//input.open("multi-configuration.dat");
		in.open(name.data());
		keyword="CORE";
    	do
		{
	    	in>>word;
		}while(strcmp(word.data(),keyword.data())!=0);
    	do
		{
	    	in>>word;
		}while(strcmp(word.data(),keyword.data())!=0);
   /*if(multi>1)
   {
   	do
		{
	    	in>>word;
		}while(strcmp(word.data(),keyword.data())!=0);
   }*/
    	in>>word>>word>>ncore;
    	keyword="ACTIVE";
    	do
		{
     		in>>word;
		}while(strcmp(word.data(),keyword.data())!=0);
    	in>>word>>word>>nact;
		cout<<ncore<<" orbitals frozen and "<<nact<<" orbitals activated"<<endl;
		occ=new char[nact];
    	keyword="COEFFICIENT";
      for(i=1;i<=state;i++)
    {
    	do{ in>>word; }while(strcmp(word.data(),keyword.data())!=0);
    }
    	in>>word;
	   	for(i=0;i<nconf;i++)
		{
			for(j=0;j<nact;j++) in>>occ[j];
			for(h=0;h<ncore;h++) civeca[i][h]=h;
			for(j=0;j<nact;j++)
			{
				if(occ[j]=='1') {civeca[i][h]=j+ncore; h++;}
				if(h==n_alpha) break;
			}
			in>>word;
			for(j=0;j<nact;j++) in>>occ[j];
			for(h=0;h<ncore;h++) civecb[i][h]=h;
			for(j=0;j<nact;j++)
			{
				if(occ[j]=='1') {civecb[i][h]=j+ncore; h++;}
				if(h==n_beta) break;
			}
			in>>word;
			in>>ci[i];
		}
		in.close();
		cout<<"MCSCF Configuration:"<<endl;
		for(i=0;i<nconf;i++) 
		{
			for(j=0;j<n_alpha;j++) cout<<civeca[i][j];
			cout<<" | ";
			for(j=0;j<n_beta;j++) cout<<civecb[i][j];
			cout<<" | ";
			cout<<ci[i]<<endl;
		}
	}
  fout.close();
	return;
}
