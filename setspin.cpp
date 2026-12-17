#include<iostream>
#include<string>
#include"setspin.h"
#include"shared.h"
#include"myheader.h"
using namespace std;

extern int N,nels,n_alpha,n_beta;
extern int multi;

void setspin()
{
	n_alpha=0;n_beta=0;
	int internels,i;
	internels=nels;
  n_alpha=(nels+multi-1)/2;
  n_beta=nels-n_alpha;
	/*if(N==1)
	{
		if(internels>=2) { internels=internels-2; n_alpha++; n_beta++; } //1s
		while(internels>0)
		{
			if(internels>=2) { internels=internels-2; n_alpha++; n_beta++; } //2s & 3s
			else { n_alpha++; break; }
			for(i=0;i<3;i++)                                                 //2p & 3p
				if(internels>0) { n_alpha++; internels--; }
			for(i=0;i<3;i++) 
				if(internels>0) { n_beta++; internels--; }
		}
	}

	if(N>1)
	{
		if(multi==3){ n_alpha=nels/2+1; n_beta=nels/2-1;}
		else 
		{ n_alpha=nels/2+nels%2; n_beta=nels/2; }
	}*/

	cout<<"There are "<<n_alpha<<" alpha electrons and "<<n_beta<<" beta electrons"<<endl;
	return;
}

void setvalence(struct evector *R,struct centre *nu,int &ca,int &cb,char act)
{
	int i,j,k,nvels;
	k=0;
	struct evector *temp;
	temp=new evector[nels];
	int va,vb;
	va=0;vb=0;
  if(nels>4)
	{
		for(i=0;i<nels;i++)
		{
			nvels=0;
			for(j=0;j<N;j++)
			{
				if(nu[j].charge<=10)
				{if(vecsize(vecsub(R[i],nu[j].r))<=0.001)
				{ //valence[i]=-1-i; 
				  if(R[i].spin=="alpha") 
				  {
					  ca=ca+1;
					  shift(temp[n_alpha-ca],R[i]);
				  }
				  else 
				  {
					  cb=cb+1;
					  shift(temp[nels-cb],R[i]);
				  }
				  break;}
				else nvels=nvels+1;
				}
				if(nu[j].charge>10&&nu[j].charge<=18)
				{if(vecsize(vecsub(R[i],nu[j].r))<=0.2)
				{ //valence[i]=-1-i; 
				  if(R[i].spin=="alpha") 
				  {
					  ca=ca+1;
					  shift(temp[n_alpha-ca],R[i]);
				  }
				  else 
				  {
					  cb=cb+1;
					  shift(temp[nels-cb],R[i]);
				  }
				  break;}
				else nvels=nvels+1;
				}
        if(nu[j].charge>18)
				{if(vecsize(vecsub(R[i],nu[j].r))<=0.31)
				{ //valence[i]=-1-i; 
				  if(R[i].spin=="alpha") 
				  {
					  ca=ca+1;
					  shift(temp[n_alpha-ca],R[i]);
				  }
				  else 
				  {
					  cb=cb+1;
					  shift(temp[nels-cb],R[i]);
				  }
				  break;}
				else nvels=nvels+1;
				}
			}
			if(nvels==N) 
			{ if(R[i].spin=="alpha"){ shift(temp[va],R[i]); va++;}
			else { shift(temp[n_alpha+vb],R[i]); vb++;}
			k=k+1; }
		}
		for(i=0;i<nels;i++)
		{
			if(act=='y') shift(R[i],temp[i]);
			R[i].label=i;
			if((i>=n_alpha-ca&&i<n_alpha)||(i>=nels-cb&&i<nels)) valence[i]=-1-R[i].label;
			else valence[i]=R[i].label;
		}
	}
	else 
	{
		if(nels>2)
		{
			for(i=0;i<nels;i++)
			{
				nvels=0;
				for(j=0;j<N;j++)
				{
					if(vecsize(vecsub(R[i],nu[j].r))<=0.001)
					{  valence[i]=-1-i; break;}
					else nvels=nvels+1;
				}
				if(nvels==N){ valence[i]=i; k=k+1; }
				R[i].label=i;
			}
		}
		else
		{
			k=nels; 
			for(i=0;i<nels;i++) {R[i].label=i; valence[i]=R[i].label;}
		}
	}
	cout<<"Number of valence electrons: "<<k<<endl;
	for(i=0;i<nels;i++) cout<<valence[i]<<" ";
	cout<<endl;
	delete []temp; temp=NULL;
	return;
}


