#include<iostream>
#include<string.h>
#include<cmath>
#include"myheader.h"
#include"setbasis.h"

using namespace std;

void setbasis()
{
	int i;

	basis[0].index=1;
	for(i=1;i<nbasis;i++)
	{
		if(basis[i].centre==basis[i-1].centre)
			basis[i].index=basis[i-1].index+1;
		else basis[i].index=1;
	}
	for(i=0;i<nbasis;i++)
	{
	if(strcmp(basis[i].element.data(),"H")==0)  basis[i].number=1;
	if(strcmp(basis[i].element.data(),"HE")==0) basis[i].number=2;
	if(strcmp(basis[i].element.data(),"LI")==0) basis[i].number=3;
	if(strcmp(basis[i].element.data(),"BE")==0) basis[i].number=4;
	if(strcmp(basis[i].element.data(),"B")==0)  basis[i].number=5;
	if(strcmp(basis[i].element.data(),"C")==0)  basis[i].number=6;
	if(strcmp(basis[i].element.data(),"N")==0)  basis[i].number=7;
	if(strcmp(basis[i].element.data(),"O")==0)  basis[i].number=8;
	if(strcmp(basis[i].element.data(),"F")==0)  basis[i].number=9;
	if(strcmp(basis[i].element.data(),"NE")==0) basis[i].number=10;
 	if(strcmp(basis[i].element.data(),"P")==0) basis[i].number=15;
 	if(strcmp(basis[i].element.data(),"S")==0)  basis[i].number=16;
	if(strcmp(basis[i].element.data(),"CL")==0) basis[i].number=17;
  if(strcmp(basis[i].element.data(),"AR")==0) basis[i].number=18;
  if(strcmp(basis[i].element.data(),"CA")==0) basis[i].number=20;
  if(strcmp(basis[i].element.data(),"SC")==0) basis[i].number=21;
  if(strcmp(basis[i].element.data(),"TI")==0) basis[i].number=22;
  if(strcmp(basis[i].element.data(),"V")==0) basis[i].number=23;
  if(strcmp(basis[i].element.data(),"CR")==0) basis[i].number=24;
  if(strcmp(basis[i].element.data(),"MN")==0) basis[i].number=25;
  if(strcmp(basis[i].element.data(),"FE")==0) basis[i].number=26;
  if(strcmp(basis[i].element.data(),"CO")==0) basis[i].number=27;
  if(strcmp(basis[i].element.data(),"NI")==0) basis[i].number=28;
  if(strcmp(basis[i].element.data(),"CU")==0) basis[i].number=29;
  if(strcmp(basis[i].element.data(),"ZN")==0) basis[i].number=30;
 	}
}
