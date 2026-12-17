#include<iostream>
#include<fstream>
#include<iomanip>
#include<string.h>
#include<sstream>
#include"myheader.h"
#include"output.h"
#include"determinant.h"

using namespace std;

void povray(string s,struct evector ***coor,struct evector **average,int steps,int row,int column)
{
	ofstream fout;
	int i,j,k;
	double x=0.0,y=0.0,z=0.0;
	for(i=0;i<N;i++)
	{
		x=x+nucleus[i].r.x;
		y=y+nucleus[i].r.y;
		z=z+nucleus[i].r.z;
	}
	x=x/N;
	y=y/N;
	z=z/N;

	string s2=".pov";


	const char *mystr=s.append("-Average.pov").c_str();
	fout.open(mystr);
	if(fout.is_open())
	{
		fout<<"#include\"colors.inc\" "<<endl;
		fout<<"#include\"shapes.inc\" "<<endl;
		fout<<"#include\"textures.inc\" "<<endl;
		fout<<"#include\"arrays.inc\" "<<endl;
		fout<<endl;
		fout<<"background { color Cyan }"<<endl<<endl;
		fout<<"#if(clock<="<<steps-50<<")"<<endl;
		fout<<"camera"<<endl;
		fout<<"{ location <"<<x<<","<<y<<","<<-3+z<<">"<<endl;
		fout<<"  look_at <"<<x<<","<<y<<","<<z<<">"<<endl;
		fout<<"  up 1.25*y"<<endl;
		fout<<"  right 1.5*x }"<<endl<<"#end"<<endl;
        fout<<"#if(clock>"<<steps-50<<")"<<endl;
		fout<<"camera"<<endl;
		fout<<"{ location <"<<x<<","<<y<<","<<-3+z<<">"<<endl;
		fout<<"  look_at <"<<x<<","<<y<<","<<z<<">"<<endl;
		fout<<"  up 1.25*y"<<endl;
		fout<<"  right 1.5*x "<<endl;
	    fout<<"  rotate<0,1.8*(clock-"<<steps-50<<"),0> }"<<endl<<"#end"<<endl;
		fout<<"#declare max_ele="<<column<<";"<<endl;
		fout<<"#declare max_time="<<steps+1<<";"<<endl;

		fout<<"#declare X=array[max_ele][max_time] {"<<endl;
		for(j=0;j<column;j++)
		{
			fout<<"{";
			for(k=0;k<=steps;k++)
			{ fout<<average[k][j].x<<","; if((k+1)%10==0) fout<<endl; }
			fout<<" },"<<endl;
		}
		fout<<" }"<<endl;
		fout<<"#declare Y=array[max_ele][max_time] {"<<endl;
		for(j=0;j<column;j++)
		{
			fout<<"{";
			for(k=0;k<=steps;k++)
			{ fout<<average[k][j].y<<","; if((k+1)%10==0) fout<<endl; }
			fout<<" },"<<endl;
		}
		fout<<" }"<<endl;
		fout<<"#declare Z=array[max_ele][max_time] {"<<endl;
		for(j=0;j<column;j++)
		{
			fout<<"{";
			for(k=0;k<=steps;k++)
			{ fout<<average[k][j].z<<","; if((k+1)%10==0) fout<<endl; }
			fout<<" },"<<endl;
		}
		fout<<" }"<<endl;
		fout<<"#declare spin=array[max_ele] {"<<endl;
		for(j=0;j<column;j++)
		{
			if(average[0][j].spin=="alpha") fout<<"Red,";
			else fout<<"Blue,";
			if((j+1)%10==0) fout<<endl; 
		}
		fout<<" }"<<endl;

		fout<<"#declare i=0;"<<endl;
		fout<<"#while(i<max_ele)"<<endl;
		for(k=0;k<column;k++)
		{
			fout<<"sphere"<<endl;
			fout<<"{ <"<<"X[i][clock],Y[i][clock],Z[i][clock]>,0.05"<<endl;
			fout<<"texture { pigment { color spin[i] } }"<<endl;
			fout<<"}"<<endl;
		}
		fout<<"#declare i=i+1;"<<endl;
		fout<<"#end"<<endl;
		fout<<endl;

		for(i=0;i<N;i++)
		{
			fout<<"sphere"<<endl;
			if(strcmp(nucleus[i].name.data(),"H")==0){
				fout<<"{ <"<<nucleus[i].r.x<<","<<nucleus[i].r.y<<","<<nucleus[i].r.z<<">,0.05"<<endl;
				fout<<"  texture { pigment { color Grey } }"<<endl;}
			if(strcmp(nucleus[i].name.data(),"HE")==0){
				fout<<"{ <"<<nucleus[i].r.x<<","<<nucleus[i].r.y<<","<<nucleus[i].r.z<<">,0.055"<<endl;
				fout<<"  texture { pigment { color Black } }"<<endl;} 
			if(strcmp(nucleus[i].name.data(),"LI")==0){
				fout<<"{ <"<<nucleus[i].r.x<<","<<nucleus[i].r.y<<","<<nucleus[i].r.z<<">,0.06"<<endl;
				fout<<"  texture { pigment { color Pink } }"<<endl;} 
	        if(strcmp(nucleus[i].name.data(),"BE")==0){
				fout<<"{ <"<<nucleus[i].r.x<<","<<nucleus[i].r.y<<","<<nucleus[i].r.z<<">,0.065"<<endl;
				fout<<"  texture { pigment { color Black } }"<<endl;} 
	        if(strcmp(nucleus[i].name.data(),"B")==0){
				fout<<"{ <"<<nucleus[i].r.x<<","<<nucleus[i].r.y<<","<<nucleus[i].r.z<<">,0.07"<<endl;
				fout<<"  texture { pigment { color Black } }"<<endl;}  
	        if(strcmp(nucleus[i].name.data(),"C")==0){
				fout<<"{ <"<<nucleus[i].r.x<<","<<nucleus[i].r.y<<","<<nucleus[i].r.z<<">,0.075"<<endl;
				fout<<"  texture { pigment { color Black } }"<<endl;}
	        if(strcmp(nucleus[i].name.data(),"N")==0){
				fout<<"{ <"<<nucleus[i].r.x<<","<<nucleus[i].r.y<<","<<nucleus[i].r.z<<">,0.08"<<endl;
				fout<<"  texture { pigment { color Black } }"<<endl;}  
	        if(strcmp(nucleus[i].name.data(),"O")==0){
				fout<<"{ <"<<nucleus[i].r.x<<","<<nucleus[i].r.y<<","<<nucleus[i].r.z<<">,0.085"<<endl;
				fout<<"  texture { pigment { color White } }"<<endl;}  
	        if(strcmp(nucleus[i].name.data(),"F")==0){
				fout<<"{ <"<<nucleus[i].r.x<<","<<nucleus[i].r.y<<","<<nucleus[i].r.z<<">,0.09"<<endl;
				fout<<"  texture { pigment { color Orange } }"<<endl;}  
	        if(strcmp(nucleus[i].name.data(),"NE")==0){
				fout<<"{ <"<<nucleus[i].r.x<<","<<nucleus[i].r.y<<","<<nucleus[i].r.z<<">,0.095"<<endl;
				fout<<"  texture { pigment { color Black } }"<<endl;} 
	        if(strcmp(nucleus[i].name.data(),"CL")==0){
				fout<<"{ <"<<nucleus[i].r.x<<","<<nucleus[i].r.y<<","<<nucleus[i].r.z<<">,0.1"<<endl;
				fout<<"  texture { pigment { color Green } }"<<endl;} 
	        if(strcmp(nucleus[i].name.data(),"S")==0){
				fout<<"{ <"<<nucleus[i].r.x<<","<<nucleus[i].r.y<<","<<nucleus[i].r.z<<">,0.105"<<endl;
				fout<<"  texture { pigment { color Yellow } }"<<endl;}
          if(strcmp(nucleus[i].name.data(),"P")==0){
				fout<<"{ <"<<nucleus[i].r.x<<","<<nucleus[i].r.y<<","<<nucleus[i].r.z<<">,0.105"<<endl;
				fout<<"  texture { pigment { color Orange } }"<<endl;}    
	
			fout<<"}"<<endl;
		}
		fout<<"light_source { <1500,2500,-2500> color White }"<<endl;
	}
	fout.close();

	cout<<"Povray: done"<<endl;
	return;
}

void multi_povray(string s,struct evector ***coor,struct evector ***multi_average,int steps,int row,int column,int multi)
{
	ofstream fout;
	int i,j,k,mul;
	double x=0.0,y=0.0,z=0.0;
	for(i=0;i<N;i++)
	{
		x=x+nucleus[i].r.x;
		y=y+nucleus[i].r.y;
		z=z+nucleus[i].r.z;
	}
	x=x/N;
	y=y/N;
	z=z/N;

	char nu[3];
	for(mul=0;mul<multi;mul++)
	{
		string s2=s;
		sprintf(nu,"%d",mul+1);
		const char *mystr=s2.append("-").append(nu).append("-Average.pov").c_str();
		fout.open(mystr);
		if(fout.is_open())
		{
			fout<<"#include\"colors.inc\" "<<endl;
			fout<<"#include\"shapes.inc\" "<<endl;
			fout<<"#include\"textures.inc\" "<<endl;
			fout<<"#include\"arrays.inc\" "<<endl;
			fout<<endl;
			fout<<"background { color Cyan }"<<endl<<endl;
			fout<<"#if(clock<="<<steps-50<<")"<<endl;
			fout<<"camera"<<endl;
			fout<<"{ location <"<<x<<","<<y<<","<<-3+z<<">"<<endl;
		    fout<<"  look_at <"<<x<<","<<y<<","<<z<<">"<<endl;
	     	fout<<"  up 1.25*y"<<endl;
	    	fout<<"  right 1.5*x }"<<endl<<"#end"<<endl;
            fout<<"#if(clock>"<<steps-50<<")"<<endl;
		    fout<<"camera"<<endl;
		    fout<<"{ location <"<<x<<","<<y<<","<<-3+z<<">"<<endl;
		    fout<<"  look_at <"<<x<<","<<y<<","<<z<<">"<<endl;
		    fout<<"  up 1.25*y"<<endl;
		    fout<<"  right 1.5*x "<<endl;
	        fout<<"  rotate<0,1.8*(clock-"<<steps-50<<"),0> }"<<endl<<"#end"<<endl;
		    fout<<"#declare max_ele="<<column<<";"<<endl;
		    fout<<"#declare max_time="<<steps+1<<";"<<endl;
			fout<<"#declare X=array[max_ele][max_time] {"<<endl;
		    for(j=0;j<column;j++)
			{
				fout<<"{";
			    for(k=0;k<=steps;k++)
				{ fout<<multi_average[mul][k][j].x<<","; if((k+1)%10==0) fout<<endl; }
			    fout<<" },"<<endl;
			}
			fout<<" }"<<endl;
		    fout<<"#declare Y=array[max_ele][max_time] {"<<endl;
		    for(j=0;j<column;j++)
			{
				fout<<"{";
			    for(k=0;k<=steps;k++)
				{ fout<<multi_average[mul][k][j].y<<","; if((k+1)%10==0) fout<<endl; }
			    fout<<" },"<<endl;
			}
		    fout<<" }"<<endl;
		    fout<<"#declare Z=array[max_ele][max_time] {"<<endl;
		    for(j=0;j<column;j++)
			{
				fout<<"{";
			    for(k=0;k<=steps;k++)
				{ fout<<multi_average[mul][k][j].z<<","; if((k+1)%10==0) fout<<endl; }
			    fout<<" },"<<endl;
			}
			fout<<" }"<<endl;
		    fout<<"#declare spin=array[max_ele] {"<<endl;
		    for(j=0;j<column;j++)
			{
				if(multi_average[mul][0][j].spin=="alpha") fout<<"Red,";
			    else fout<<"Blue,";
			    if((j+1)%10==0) fout<<endl; 
			}
		    fout<<" }"<<endl;
			fout<<"#declare i=0;"<<endl;
		    fout<<"#while(i<max_ele)"<<endl;
		    for(k=0;k<column;k++)
			{
				fout<<"sphere"<<endl;
			    fout<<"{ <"<<"X[i][clock],Y[i][clock],Z[i][clock]>,0.05"<<endl;
			    fout<<"texture { pigment { color spin[i] } }"<<endl;
			    fout<<"}"<<endl;
			}
		    fout<<"#declare i=i+1;"<<endl;
		    fout<<"#end"<<endl;
		    fout<<endl;
			for(i=0;i<N;i++)
			{
				fout<<"sphere"<<endl;
			    if(strcmp(nucleus[i].name.data(),"H")==0){
					fout<<"{ <"<<nucleus[i].r.x<<","<<nucleus[i].r.y<<","<<nucleus[i].r.z<<">,0.05"<<endl;
				    fout<<"  texture { pigment { color Grey } }"<<endl;}
			    if(strcmp(nucleus[i].name.data(),"HE")==0){
				    fout<<"{ <"<<nucleus[i].r.x<<","<<nucleus[i].r.y<<","<<nucleus[i].r.z<<">,0.055"<<endl;
				    fout<<"  texture { pigment { color Black } }"<<endl;} 
			    if(strcmp(nucleus[i].name.data(),"LI")==0){
				    fout<<"{ <"<<nucleus[i].r.x<<","<<nucleus[i].r.y<<","<<nucleus[i].r.z<<">,0.06"<<endl;
				    fout<<"  texture { pigment { color Pink } }"<<endl;} 
	            if(strcmp(nucleus[i].name.data(),"BE")==0){
				    fout<<"{ <"<<nucleus[i].r.x<<","<<nucleus[i].r.y<<","<<nucleus[i].r.z<<">,0.065"<<endl;
				    fout<<"  texture { pigment { color Black } }"<<endl;} 
	            if(strcmp(nucleus[i].name.data(),"B")==0){
				    fout<<"{ <"<<nucleus[i].r.x<<","<<nucleus[i].r.y<<","<<nucleus[i].r.z<<">,0.07"<<endl;
				    fout<<"  texture { pigment { color Black } }"<<endl;}  
	            if(strcmp(nucleus[i].name.data(),"C")==0){
				    fout<<"{ <"<<nucleus[i].r.x<<","<<nucleus[i].r.y<<","<<nucleus[i].r.z<<">,0.075"<<endl;
				    fout<<"  texture { pigment { color Black } }"<<endl;}
	            if(strcmp(nucleus[i].name.data(),"N")==0){
				    fout<<"{ <"<<nucleus[i].r.x<<","<<nucleus[i].r.y<<","<<nucleus[i].r.z<<">,0.08"<<endl;
				    fout<<"  texture { pigment { color Black } }"<<endl;}  
	            if(strcmp(nucleus[i].name.data(),"O")==0){
				    fout<<"{ <"<<nucleus[i].r.x<<","<<nucleus[i].r.y<<","<<nucleus[i].r.z<<">,0.085"<<endl;
				    fout<<"  texture { pigment { color White } }"<<endl;}  
	            if(strcmp(nucleus[i].name.data(),"F")==0){
				    fout<<"{ <"<<nucleus[i].r.x<<","<<nucleus[i].r.y<<","<<nucleus[i].r.z<<">,0.09"<<endl;
				    fout<<"  texture { pigment { color Orange } }"<<endl;}  
	            if(strcmp(nucleus[i].name.data(),"NE")==0){
				    fout<<"{ <"<<nucleus[i].r.x<<","<<nucleus[i].r.y<<","<<nucleus[i].r.z<<">,0.095"<<endl;
				    fout<<"  texture { pigment { color Black } }"<<endl;} 
	            if(strcmp(nucleus[i].name.data(),"CL")==0){
				    fout<<"{ <"<<nucleus[i].r.x<<","<<nucleus[i].r.y<<","<<nucleus[i].r.z<<">,0.1"<<endl;
				    fout<<"  texture { pigment { color Green } }"<<endl;} 
	            if(strcmp(nucleus[i].name.data(),"S")==0){
				    fout<<"{ <"<<nucleus[i].r.x<<","<<nucleus[i].r.y<<","<<nucleus[i].r.z<<">,0.105"<<endl;
				    fout<<"  texture { pigment { color Yellow } }"<<endl;} 
            if(strcmp(nucleus[i].name.data(),"P")==0){
				fout<<"{ <"<<nucleus[i].r.x<<","<<nucleus[i].r.y<<","<<nucleus[i].r.z<<">,0.105"<<endl;
				fout<<"  texture { pigment { color Orange } }"<<endl;}  
				fout<<"}"<<endl;
			}
			fout<<"light_source { <1500,2500,-2500> color White }"<<endl;
		}
	    fout.close();
	}
	cout<<"Povray: done"<<endl;
	return;
}


void tra(string name, struct evector **in,int time, int begin, int end)
{
	ofstream out;
	const char *str=(name.append("-trajectory.csv")).c_str();
	out.open(str);
	if(!out.is_open()) {cerr<<"Failure"<<endl; return;}
	for(int i=1;i<=time;i++)
	{
		out<<i<<",";
		for(int j=begin;j<end;j++)
			out<<in[i][j].x<<","<<in[i][j].y<<","<<in[i][j].z<<",";
		out<<endl;
	}
	out.close();
	return;
}

void tra2(string name, struct evector ***in,int time, int begin, int end)
{
	ofstream out;
        stringstream ss;
        string s;
        ss<<seedflag;
        ss>>s;
        int chap=time/multiV;
	const char *str=(s.append("-distribution.csv")).c_str();
	out.open(str);
	if(!out.is_open()) {cerr<<"Failure"<<endl; return;}
	for(int i=0;i<chap;i++)
	{
		out<<i<<",";
		for(int j=begin;j<end;j++)
                   for(int k=0;k<multiV;k++)
			out<<in[timelength][i+k*chap][j].x<<","<<in[timelength][i+k*chap][j].y<<","<<in[timelength][i+k*chap][j].z<<",";
		out<<endl;
	}
	out.close();
	return;
}

void multi_output(int flag)
{
   ofstream out;
   int i,k,j,m;
   int chap=trajectory/multiV;
   double dirx,diry,dirz;
   char a[3];
   const char *mystr;
   string s2;
   for(m=0;m<multiV;m++)
   {
        sprintf(a,"%d",m+1);
        s2="V";
        mystr=s2.append(a).append("-multi_seed_W.csv").c_str();
        out.open(mystr,ios::app);
        out<<flag<<",";
        for(j=0;j<nels;j++)
        {
           dirx=0.0;diry=0.0;dirz=0.0;
           for(k=1;k<=timelength;k++)
              for(i=0;i<chap;i++)
              {  dirx+=coor[k][i+m*chap][j].x/chap/timelength;
                 diry+=coor[k][i+m*chap][j].y/chap/timelength;
                 dirz+=coor[k][i+m*chap][j].z/chap/timelength; }
           out<<dirx<<","<<diry<<","<<dirz<<",";
         }
         out<<endl;
         out.close(); 
         //sprintf(a,"%d",m+1);
        s2="V";
        mystr=s2.append(a).append("-multi_seed_V.csv").c_str();
        out.open(mystr,ios::app);
        out<<flag<<",";
        for(j=0;j<nels;j++)
        {
           dirx=0.0;diry=0.0;dirz=0.0;
           for(k=1;k<=timelength;k++)
              {  dirx+=multi_average[m][k][j].x/timelength;
                 diry+=multi_average[m][k][j].y/timelength;
                 dirz+=multi_average[m][k][j].z/timelength; }
           out<<dirx<<","<<diry<<","<<dirz<<",";
         }
         out<<endl;
         out.close();
  } 
  return;
}

void multi_tra(string name,struct evector ***multi_in,int time,int begin,int end)
{
       ofstream out;
       int mul;
       char nu[3];
	for(mul=0;mul<multiV;mul++)
	{
		string s2=name;
		sprintf(nu,"%d",mul+1);
                const char *mystr=s2.append("-").append(nu).append("-trajectory.csv").c_str();
                out.open(mystr);
                for(int i=1;i<=time;i++)
                {
                out<<i<<",";
                for(int j=begin;j<end;j++)
                        out<<multi_in[mul][i][j].x<<","<<multi_in[mul][i][j].y<<","<<multi_in[mul][i][j].z<<",";
                 out<<endl;
                }
           out.close();
          }
         return; 
}

void lastaverage(string name, struct evector **in, int time, int begin, int end)
{
	ofstream out;
	string str1;
	str1=name;
	const char *str=(str1.append(" equilibrium position.dat")).c_str();
	out.open(str,ios::app);
	if(!out.is_open()) {cerr<<"Failure"<<endl; return;}
	for(int j=begin;j<end;j++)
	{   out<<in[time][j].x<<" "<<in[time][j].y<<" "<<in[time][j].z<<" "<<in[time][j].spin;
		out<<endl;
	}
	out.close();
	return;
}

void multi_lastaverage(string name,struct evector ***multi_in,int time,int begin, int end)
{
	ofstream out;
	string str1;
	char a[3];
    for(int i=0;i<multiV;i++)
	{
		str1=name;
		sprintf(a,"%d",i+1);
		const char *str=str1.append("-").append(a).append("-equilibrium position.dat").c_str();
		out.open(str);
		for(int j=begin;j<end;j++)
		{
			out<<multi_in[i][time][j].x<<" "<<multi_in[i][time][j].y<<" "<<multi_in[i][time][j].z<<" "<<multi_in[i][time][j].spin;
			out<<endl;
		}
		out.close();
	}
	return;
}

void maxoutput(struct evector *R, string name)
{
	string st1;
	st1=name;
	const char *str=(st1.append("-max configuration.dat")).c_str();
	ofstream out;
	int i;
	out.open(str);
	if(!out.is_open()) cerr<<"Error in max file..."<<endl;
	for(i=0;i<nels;i++)
		out<<R[i].x<<" "<<R[i].y<<" "<<R[i].z<<endl;
	out.close();

	st1=name;
	str=(st1.append("-max.pov")).c_str();
	out.open(str);
	if(out.is_open())
	{
		out<<"#include\"colors.inc\" "<<endl;
		out<<"#include\"shapes.inc\" "<<endl;
		out<<"#include\"textures.inc\" "<<endl;
		out<<"#include\"arrays.inc\" "<<endl;
		out<<endl;
		out<<"background { color White }"<<endl<<endl;
		out<<"camera"<<endl;
		out<<"{ location <0,0,-3>"<<endl;
		out<<"  look_at <0,0,0>"<<endl;
		out<<"  up 1*y"<<endl;
		out<<"  right 1.5*x"<<endl;
	    out<<"  rotate <0,0,0> }"<<endl<<endl;
		for(i=0;i<nels;i++)
		{
			out<<"sphere"<<endl;
			out<<"{ <"<<R[i].x<<","<<R[i].y<<","<<R[i].z<<">,0.05"<<endl;
			if(R[i].spin=="alpha") out<<"  texture { pigment { color Red } }"<<endl;
			else out<<"  texture { pigment { color Blue } }"<<endl;
			out<<"}";
		}
		out<<endl;
		for(i=0;i<N;i++)
		{
			out<<"sphere"<<endl;
			if(strcmp(nucleus[i].name.data(),"H")==0){
				out<<"{ <"<<nucleus[i].r.x<<","<<nucleus[i].r.y<<","<<nucleus[i].r.z<<">,0.05"<<endl;
				out<<"  texture { pigment { color Grey } }"<<endl;}
			if(strcmp(nucleus[i].name.data(),"HE")==0){
				out<<"{ <"<<nucleus[i].r.x<<","<<nucleus[i].r.y<<","<<nucleus[i].r.z<<">,0.055"<<endl;
				out<<"  texture { pigment { color Black } }"<<endl;} 
			if(strcmp(nucleus[i].name.data(),"LI")==0){
				out<<"{ <"<<nucleus[i].r.x<<","<<nucleus[i].r.y<<","<<nucleus[i].r.z<<">,0.06"<<endl;
				out<<"  texture { pigment { color Pink } }"<<endl;} 
	        if(strcmp(nucleus[i].name.data(),"BE")==0){
				out<<"{ <"<<nucleus[i].r.x<<","<<nucleus[i].r.y<<","<<nucleus[i].r.z<<">,0.065"<<endl;
				out<<"  texture { pigment { color Black } }"<<endl;} 
	        if(strcmp(nucleus[i].name.data(),"B")==0){
				out<<"{ <"<<nucleus[i].r.x<<","<<nucleus[i].r.y<<","<<nucleus[i].r.z<<">,0.07"<<endl;
				out<<"  texture { pigment { color Black } }"<<endl;}  
	        if(strcmp(nucleus[i].name.data(),"C")==0){
				out<<"{ <"<<nucleus[i].r.x<<","<<nucleus[i].r.y<<","<<nucleus[i].r.z<<">,0.075"<<endl;
				out<<"  texture { pigment { color Black } }"<<endl;}
	        if(strcmp(nucleus[i].name.data(),"N")==0){
				out<<"{ <"<<nucleus[i].r.x<<","<<nucleus[i].r.y<<","<<nucleus[i].r.z<<">,0.08"<<endl;
				out<<"  texture { pigment { color Black } }"<<endl;}  
	        if(strcmp(nucleus[i].name.data(),"O")==0){
				out<<"{ <"<<nucleus[i].r.x<<","<<nucleus[i].r.y<<","<<nucleus[i].r.z<<">,0.085"<<endl;
				out<<"  texture { pigment { color White } }"<<endl;}  
	        if(strcmp(nucleus[i].name.data(),"F")==0){
				out<<"{ <"<<nucleus[i].r.x<<","<<nucleus[i].r.y<<","<<nucleus[i].r.z<<">,0.09"<<endl;
				out<<"  texture { pigment { color Orange } }"<<endl;}  
	        if(strcmp(nucleus[i].name.data(),"NE")==0){
				out<<"{ <"<<nucleus[i].r.x<<","<<nucleus[i].r.y<<","<<nucleus[i].r.z<<">,0.095"<<endl;
				out<<"  texture { pigment { color Black } }"<<endl;} 
	        if(strcmp(nucleus[i].name.data(),"CL")==0){
				out<<"{ <"<<nucleus[i].r.x<<","<<nucleus[i].r.y<<","<<nucleus[i].r.z<<">,0.1"<<endl;
				out<<"  texture { pigment { color Green } }"<<endl;} 
	        if(strcmp(nucleus[i].name.data(),"S")==0){
				out<<"{ <"<<nucleus[i].r.x<<","<<nucleus[i].r.y<<","<<nucleus[i].r.z<<">,0.105"<<endl;
				out<<"  texture { pigment { color Yellow } }"<<endl;}
        if(strcmp(nucleus[i].name.data(),"P")==0){
				out<<"{ <"<<nucleus[i].r.x<<","<<nucleus[i].r.y<<","<<nucleus[i].r.z<<">,0.105"<<endl;
				out<<"  texture { pigment { color Orange } }"<<endl;}   
	
			out<<"}"<<endl;
		}
		out<<"light_source { <1500,2500,-2500> color White }"<<endl;
	}
	out.close();
	return;
}

void multi_wfn(struct evector ***multi_aver)
{
	string str;
	ofstream fout;
	const char *str1;
	int i,j;
	double *averagewave;                       // monitor the change of wavefunction in DVMS
	averagewave=new double[timelength+1];
	for(j=0;j<multiV;j++)
	{
		stringstream stream;
	    stream<<j+1;
		stream>>str;
		str1=str.append("-wavefunction.csv").c_str();
		for(i=0;i<=timelength;i++) averagewave[i]=doofus(multi_aver[j][i]);
		fout.open(str1);
		if(fout.is_open())
		{
			for(i=0;i<timelength;i++) fout<<averagewave[i]<<endl;
		}
		fout.close();
	}
	cout<<"wavefunction curve: done."<<endl;//
	delete []averagewave;
	return;
}

void permout(int **ina,int **inb,int ra,int rb,int ca,int cb)
{
	int i,j;
	ofstream out;
	out.open("Voronoi-alpha.dat");
	for(i=0;i<ra;i++)
	{
		for(j=0;j<ca;j++) out<<ina[i][j]<<"  ";
		out<<endl;
	}
	out.close();
	out.open("Voronoi-beta.dat");
	for(i=0;i<rb;i++)
	{
		for(j=0;j<cb;j++) out<<inb[i][j]<<"  ";
		out<<endl;
	}
	out.close();
	return;
}


