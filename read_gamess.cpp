#include<iostream>
#include<fstream>
#include<cmath>
#include<cstdio>
#include<string.h>
#include<cstdlib>
#include"nrutil.h"
#include"myheader.h"
#include"read_gamess.h"
using namespace std;

void read_gamess()
{
	ifstream fin1;
	ofstream fout1;
	char string1[80];
    string keyword,name;
	char character;
	int flag,i,j,k,dummy,local=0,nlines,norbs,a;
	
	nucleus=new centre[N];

	cout<<"Please input the log file name(e.g. NO.log): ";
	cin>>name;
	molecule=name;
	molecule.erase(molecule.end()-4,molecule.end());

	cout<<"opening "<<name<<endl;
	
	fin1.open(name.data());
	do
	{
		fin1>>name;
	}while(strcmp(name.data(),"Z")!=0);
	flag=0;
	while(flag==0)
	{
		if(strcmp(name.data(),"Z")==0)
		{
			flag=1;
		
			for(i=0;i<N;i++)
			{
				fin1>>nucleus[i].name; cout<<nucleus[i].name<<" "; 
				fin1>>nucleus[i].charge; cout<<nucleus[i].charge<<" ";
				fin1>>nucleus[i].r.x; cout<<nucleus[i].r.x<<" ";
				fin1>>nucleus[i].r.y; cout<<nucleus[i].r.y<<" ";
				fin1>>nucleus[i].r.z; cout<<nucleus[i].r.z<<" ";
				cout<<endl;
			}
			do
			{
				fin1>>name;
			}while(strcmp(name.data(),"=")!=0);
			do
			{
				fin1>>name;
			}while(strcmp(name.data(),"=")!=0);
			
			fin1>>nbasis;
			cout<<"There are "<<nbasis<<" basis functions"<<endl;

			c=dmatrix(1,nbasis,1,nbasis);
			cbeta=dmatrix(1,nbasis,1,nbasis);

			do
			{
				fin1>>name;
			}while(strcmp(name.data(),"=")!=0);
			fin1>>nels;
			cout<<"There are "<<nels<<" electrons"<<endl;
			do{ fin1>>name; }while(strcmp(name.data(),"=")!=0);
			do{ fin1>>name; }while(strcmp(name.data(),"=")!=0);
			fin1>>multi; cout<<"The state of multipilicity = "<<multi<<endl;
		}

	}
	
	if(local==0)keyword="EIGENVECTORS";
	if(local==1)keyword="LOCALIZED";
	cout<<keyword<<endl;

	flag=0;
	while(flag==0)
	{
		do
		{
			fin1>>name;
		}while(strcmp(name.data(),keyword.data())!=0);
		if(strcmp(name.data(),keyword.data())==0)
		{
			flag=1;
			fin1>>name;

			basis=new basis_function[nbasis];
			if(local==0)norbs=nbasis;
			if(local==1)norbs=nels/2;
			c=new double*[nbasis];                                      //to be deleted in main
			for(i=0;i<nbasis;i++)c[i]=new double[norbs];                //to be deleted in main
			k=norbs/5;
			cout<<"we will read "<<k<<" lots of 5"<<endl;
			cout<<endl;

			for(j=0;j<k;j++)
			{   
				for(i=0;i<15;i++)
					fin1>>name;
				for(i=0;i<nbasis;i++)
				{
					fin1>>dummy; cout<<dummy<<" ";
					fin1>>basis[i].element; cout<<basis[i].element<<" ";
					fin1>>basis[i].centre;  cout<<basis[i].centre<<" ";
					fin1>>basis[i].descriptor;  cout<<basis[i].descriptor<<" ";
					fin1>>c[i][j*5]>>c[i][j*5+1]>>c[i][j*5+2]>>c[i][j*5+3]>>c[i][j*5+4];
					cout<<c[i][j*5]<<" "<<c[i][j*5+1]<<" "<<c[i][j*5+2]<<" "<<c[i][j*5+3]<<" "<<c[i][j*5+4];
					cout<<endl;
				}
				cout<<endl;
			}
			if(nbasis%5!=0)
			{
                a=nbasis%5;
				for(i=0;i<3*a;i++)
					fin1>>name;
				for(i=0;i<nbasis;i++)
				{
					fin1>>dummy; 
					fin1>>basis[i].element>>basis[i].centre>>basis[i].descriptor;
					cout<<dummy<<" "<<basis[i].element<<" "<<basis[i].centre<<" "<<basis[i].descriptor<<" ";
					for(j=0;j<a;j++)
					{
						fin1>>c[i][k*5+j];
						cout<<c[i][k*5+j]<<" ";
					}
					cout<<endl;
				}
				cout<<endl;
			}
		}
		if(mode==3){
			do
		{
			fin1>>name;
		}while(strcmp(name.data(),keyword.data())!=0);
		if(strcmp(name.data(),keyword.data())==0)
		{
			flag=1;
			fin1>>name;
			cbeta=new double*[nbasis];                                      //to be deleted in main
			for(i=0;i<nbasis;i++)cbeta[i]=new double[norbs];                //to be deleted in main
			k=norbs/5;
			cout<<"we will read "<<k<<" lots of 5"<<endl;
			cout<<endl;

			for(j=0;j<k;j++)
			{   
				for(i=0;i<15;i++)
					fin1>>name;
				for(i=0;i<nbasis;i++)
				{
					fin1>>dummy; cout<<dummy<<" ";
					fin1>>name; cout<<name<<" ";
					fin1>>name;  cout<<name<<" ";
					fin1>>name;  cout<<name<<" ";
					fin1>>cbeta[i][j*5]>>cbeta[i][j*5+1]>>cbeta[i][j*5+2]>>cbeta[i][j*5+3]>>cbeta[i][j*5+4];
					cout<<cbeta[i][j*5]<<" "<<cbeta[i][j*5+1]<<" "<<cbeta[i][j*5+2]<<" "<<cbeta[i][j*5+3]<<" "<<cbeta[i][j*5+4];
					cout<<endl;
				}
				cout<<endl;
			}
			if(nbasis%5!=0)
			{
                a=nbasis%5;
				for(i=0;i<3*a;i++)
					fin1>>name;
				for(i=0;i<nbasis;i++)
				{
					fin1>>dummy; 
					fin1>>name>>name>>name;
					cout<<dummy<<" "<<name<<" "<<name<<" "<<name<<" ";
					for(j=0;j<a;j++)
					{
						fin1>>cbeta[i][k*5+j];
						cout<<cbeta[i][k*5+j]<<" ";
					}
					cout<<endl;
				}
				cout<<endl;
			}
		}
		}
	}
	fin1.close();
	return;
}

void read_mcscfgamess()
{
	ifstream fin1;
	ofstream fout1;
	char string1[80];
    string keyword,name;
	char character;
	int flag,i,j,k,dummy,local=0,nlines,norbs,a;
	
	nucleus=new centre[N];

	cout<<"Please input the log file name(e.g. O2.log): ";
	cin>>name;
	//name="O2.log";
	molecule=name;
	molecule.erase(molecule.end()-4,molecule.end());

	cout<<"opening "<<name<<endl;
	
	fin1.open(name.data());
	do
	{
		fin1>>name;
	}while(strcmp(name.data(),"Z")!=0);
	flag=0;
	while(flag==0)
	{
		if(strcmp(name.data(),"Z")==0)
		{
			flag=1;
		
			for(i=0;i<N;i++)
			{
				fin1>>nucleus[i].name; cout<<nucleus[i].name<<" "; 
				fin1>>nucleus[i].charge; cout<<nucleus[i].charge<<" ";
				fin1>>nucleus[i].r.x; cout<<nucleus[i].r.x<<" ";
				fin1>>nucleus[i].r.y; cout<<nucleus[i].r.y<<" ";
				fin1>>nucleus[i].r.z; cout<<nucleus[i].r.z<<" ";
				cout<<endl;
			}
			do
			{
				fin1>>name;
			}while(strcmp(name.data(),"=")!=0);
			do
			{
				fin1>>name;
			}while(strcmp(name.data(),"=")!=0);
			
			fin1>>nbasis;
			cout<<"There are "<<nbasis<<" basis functions"<<endl;

			c=dmatrix(1,nbasis,1,nbasis);

			do
			{
				fin1>>name;
			}while(strcmp(name.data(),"=")!=0);
			fin1>>nels;
			cout<<"There are "<<nels<<" electrons"<<endl;
			do{ fin1>>name; }while(strcmp(name.data(),"=")!=0);
			do{ fin1>>name; }while(strcmp(name.data(),"=")!=0);
			fin1>>multi; cout<<"The state of multipilicity = "<<multi<<endl;
		}

	}
	
	if(local==0)keyword="OPTIMIZED";
	if(local==1)keyword="LOCALIZED";
	cout<<keyword<<endl;

	flag=0;
	while(flag==0)
	{
		do
		{
			fin1>>name;
		}while(strcmp(name.data(),keyword.data())!=0); //cout<<name<<endl;
		do {fin1>>name; }while(strcmp(name.data(),keyword.data())!=0);
		if(strcmp(name.data(),keyword.data())==0)
		{
			cout<<name;
			flag=1;
			fin1>>name; //cout<<name<<" ";
			fin1>>name; //cout<<name;

			basis=new basis_function[nbasis];
			if(local==0)norbs=nbasis;
			if(local==1)norbs=nels/2;
			c=new double*[nbasis];                                      //to be deleted in main
			for(i=0;i<nbasis;i++)c[i]=new double[norbs];                //to be deleted in main
			k=norbs/5;
			cout<<"we will read "<<k<<" lots of 5"<<endl;
			cout<<endl;

			for(j=0;j<k;j++)
			{   
				for(i=0;i<15;i++)
					fin1>>name;
				for(i=0;i<nbasis;i++)
				{
					fin1>>dummy; cout<<dummy<<" ";
					fin1>>basis[i].element; cout<<basis[i].element<<" ";
					fin1>>basis[i].centre;  cout<<basis[i].centre<<" ";
					fin1>>basis[i].descriptor;  cout<<basis[i].descriptor<<" ";
					fin1>>c[i][j*5]>>c[i][j*5+1]>>c[i][j*5+2]>>c[i][j*5+3]>>c[i][j*5+4];
					cout<<c[i][j*5]<<" "<<c[i][j*5+1]<<" "<<c[i][j*5+2]<<" "<<c[i][j*5+3]<<" "<<c[i][j*5+4];
					cout<<endl;
				}
				cout<<endl;
			}
			if(nbasis%5!=0)
			{
                a=nbasis%5;
				for(i=0;i<3*a;i++)
					fin1>>name;
				for(i=0;i<nbasis;i++)
				{
					fin1>>dummy; 
					fin1>>basis[i].element>>basis[i].centre>>basis[i].descriptor;
					cout<<dummy<<" "<<basis[i].element<<" "<<basis[i].centre<<" "<<basis[i].descriptor<<" ";
					for(j=0;j<a;j++)
					{
						fin1>>c[i][k*5+j];
						cout<<c[i][k*5+j]<<" ";
					}
					cout<<endl;
				}
				cout<<endl;
			}
		}
	}
	fin1.close();
	return;
}
