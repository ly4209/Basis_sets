#include<iostream>
#include<fstream>
#include<cmath>
#include<string>
#include"myheader.h"
#include"dipole.h"

void charge(double &x,double &y,double &z)
{
	int i;
	x=0.0; y=0.0; z=0.0;
	for(i=0;i<N;i++)
	{
                if(nucleus[i].name=="LI")
                {x+=3*nucleus[i].r.x;y+=3*nucleus[i].r.y;z+=3*nucleus[i].r.z;}
		if(nucleus[i].name=="O") 
		{x+=8*nucleus[i].r.x;y+=8*nucleus[i].r.y;z+=8*nucleus[i].r.z;}
		if(nucleus[i].name=="H") 
		{x+=nucleus[i].r.x;y+=nucleus[i].r.y;z+=nucleus[i].r.z;}
		if(nucleus[i].name=="N")
		{x+=7*nucleus[i].r.x;y+=7*nucleus[i].r.y;z+=7*nucleus[i].r.z;}
		if(nucleus[i].name=="C")
		{x+=6*nucleus[i].r.x;y+=6*nucleus[i].r.y;z+=6*nucleus[i].r.z;}
		if(nucleus[i].name=="F")
		{x+=9*nucleus[i].r.x;y+=9*nucleus[i].r.y;z+=9*nucleus[i].r.z;}
	}
	return;
}

void dipolemoment(struct evector **R,double x,double y,double z)
{
	int i,j;
	double xx,yy,zz;
        double xxx,yyy,zzz;
	ofstream out;
	out.open("dipole.csv",ios::app);
	//xx=trajectory*x;yy=trajectory*y;zz=trajectory*z;
        xx=0.0; yy=0.0; zz=0.0;
	for(i=0;i<trajectory;i++)
	{
		xxx=x; yyy=y; zzz=z;
		for(j=0;j<nels;j++)
		{       
                	xxx-=R[i][j].x;
			yyy-=R[i][j].y;
			zzz-=R[i][j].z;
		}
		//out<<xxx<<","<<yyy<<","<<zzz;
                xx+=xxx; yy+=yyy; zz+=zzz;
	}
        //out<<","<<"average"<<",";
	out<<xx/trajectory<<","<<yy/trajectory<<","<<zz/trajectory;
	out<<endl;
	out.close();
	return;
}
