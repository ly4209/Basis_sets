#include<iostream>
#include<cmath>
#include"myheader.h"
#include"nrutil.h"
#include"wavefunc.h"
#include"maxsearch.h"

using namespace std;

int ncom;
double *pcom,*xicom;
int itmax=2000;

void erase(double pbar[],double prr[],double pr[],int n)
{
	int i;
	for(i=0;i<n;i++)
	{
		pbar[i]=0.0;
		prr[i]=0.0;
		pr[i]=0.0;
	}
}


void powell(double *p,double **xi,int n,double ftol,int &iter,double &fret,double func2(double *))
{
	int i,j,ibig;
	double *pt,*ptt,*xit;
	pt=new double[n];
	ptt=new double[n];
	xit=new double[n];
	double t,dum,fp,del,fptt;
	fret=func2(p);
	for(j=0;j<n;j++)
	{
		pt[j]=p[j];
	}
	iter=0;
	do
	{
		do
		{
			do
			{
				iter=iter+1;
				fp=fret;
				ibig=0;
				del=0.0;
				for(i=0;i<n;i++)
				{
					for(j=0;j<n;j++)
					{
						xit[j]=xi[j][i];
					} 
				    fptt=fret;
				    linmin(p,xit,n,fret);
				    if(fabs(fptt-fret)>del)
					{
						del=fabs(fptt-fret);
					    ibig=i;
					}
				}
			    if(2.0*fabs(fp-fret)<=ftol*(fabs(fp)+fabs(fret)))
				{
					erase(xit,ptt,pt,n);
				    return;
				}
			    if(iter>=itmax)
				{
					cout<<"powell exceeding maximum iterations"<<endl;
				    return;
				}
			    for(j=0;j<n;j++)
				{
					ptt[j]=2.0*p[j]-pt[j];
				    xit[j]=p[j]-pt[j];
				    pt[j]=p[j];
				}
			    fptt=func2(ptt);
			}while(fptt>=fp);
		    dum=fp-2*fret+fptt;
		    t=2.0*dum*pow((fp-fret-del),2)-del*pow((fp-fptt),2);
		}while(t>=0.0);
	    linmin(p,xit,n,fret);
		for(j=0;j<n;j++) {xi[j][ibig]=xi[j][n-1];xi[j][n-1]=xit[j];}
	}while(1);
	delete []pt; pt=NULL;
	delete []ptt; ptt=NULL;
	delete []xit; xit=NULL;
	return;
}


void linmin(double *p,double *xi,int n, double &fret)
{ 
	int j;
	double tol=0.0001;
	ncom=n;
	pcom=new double[ncom];
	xicom=new double[ncom];
	for(j=0;j<n;j++)
	{
		pcom[j]=p[j];
		xicom[j]=xi[j];
	}
	double fa,fx,fb,bx,ax=0.0;
	double xmin,xx=1.0;
	mnbrak(ax,xx,bx,fa,fx,fb,fldim);
	fret=brent(ax,xx,bx,tol,xmin,fldim);
	for(j=0;j<n;j++)
	{
		xi[j]=xmin*xi[j];
		p[j]=p[j]+xi[j];
	}
	delete []pcom; pcom=NULL;
	delete []xicom; xicom=NULL;
	return;
}

double fldim(double x)
{
	double *xt;
	int j;
	xt=new double[ncom];
	for(j=0;j<ncom;j++)
	{
		xt[j]=pcom[j]+x*xicom[j];
	}
	return wavefunc(xt);
}

void mnbrak(double &ax,double &bx,double &cx,double &fa,double &fb,double &fc,double func(double))
{
	double r,q,dum,gold=1.618034;
	int glimit=100;
	double u,ulim,fu,tiny=1e-20;
	fa=func(ax);
	fb=func(bx);
	if(fb>fa)
	{
		dum=ax;
		ax=bx;
		bx=dum;
		dum=fb;
		fb=fa;
		fa=dum;
	}
	cx=bx+gold*(bx-ax);
	fc=func(cx);
	while(fb>=fc)
	{
		r=(bx-ax)*(fb-fc);
		q=(bx-cx)*(fb-fa);
		dum=q-r;
		if(fabs(dum)<tiny) dum=tiny;
		u=bx-((bx-cx)*q-(bx-ax)*r)/(2*dum*sgn(q-r));     //
		ulim=bx+glimit*(cx-bx);
		if((bx-u)*(u-cx)>0)
		{
			fu=func(u);
			if(fu<fc)
			{
				ax=bx;
				fa=fb;
				bx=u;
				fb=fu;
				return;
			}
			else
			{
				if(fu>fb)
				{
					cx=u;
					fc=fu;
					return;
				}
			}
			u=cx+gold*(cx-bx);
			fu=func(u);
		}
		else
		{
			if((cx-u)*(u-ulim)>0)
			{
				fu=func(u);
				if(fu<fc)
				{
					bx=cx;
					cx=u;
					u=cx+gold*(cx-bx);
					fb=fc;
					fc=fu;
					fu=func(u);
				}
			}
			else
			{
				if((u-ulim)*(ulim-cx)>=0)
				{
					u=ulim;
					fu=func(u);
				}
				else
				{
					u=cx+gold*(cx-bx);
					fu=func(u);
				}
			}
		}
		ax=bx;
		bx=cx;
		cx=u;
		fa=fb;
		fb=fc;
		fc=fu;
	}
}


double brent(double ax,double bx,double cx,double tol,double &xmin,double func(double))
{
	int done,iter;
	double d,fu,r,q,p,xm,tol1,tol2,a,b,cgold=0.381966;
	double u,etemp,dum,v,w,x,e,fx,fv1,fw,zeps=0.0000000001;
	a=ax;
	if(cx<ax) a=cx;
	b=ax;
	if(cx>ax) b=cx;
	v=bx;
	w=v;
	x=v;
	e=0.0;
	fx=func(x);
	fv1=fx;
	fw=fx;
	for(iter=0;iter<itmax;iter++)
	{
		xm=0.5*(a+b);
		tol1=tol*fabs(x)+zeps;
		tol2=2.0*tol1;
		if(fabs(x-xm)<=tol2-0.5*(b-a)) break;
		done=-1;
		if(fabs(e)>tol1)
		{
			r=(x-w)*(fx-fv1);
			q=(x-v)*(fx-fw);
			p=(x-v)*q-(x-w)*r;
			q=2.0*(q-r);
			if(q>0.0) p=-p;
			q=fabs(q);
			etemp=e;
			e=d;
			dum=fabs(0.5*q*etemp);
			if(fabs(p)<dum&&p>q*(a-x)&&p<q*(b-x))
			{
				d=p/q;
				u=x+d;
				if(u-a<tol2||b-u<tol2) d=fabs(tol1)*sgn(xm-x);
				done=0;
			}
		}
		if(done!=0)   //
		{
			if(x>=xm) e=a-x;
			else e=b-x;
			d=cgold*e;
		}
		if(fabs(d)>=tol1) u=x+d;
		else u=x+fabs(tol1)*sgn(d);
		fu=func(u);
		if(fu<=fx)
		{
			if(u>=x) a=x;
			else b=x;
			v=w;
			fv1=fw;
			w=x;
			fw=fx;
			x=u;
			fx=fu;
		}
		else
		{
			if(u<x) a=u;
			else b=u;
			if(fu<=fw||w==x)
			{
				v=w;
				fv1=fw;
				w=u;
				fw=fu;
			}
			else
			{
				if(fu<=fv1||v==x||v==w)
				{
					v=u;
					fv1=fu;
				}
			}
		}
	}
	if(iter>=itmax) cout<<"brent exceed maximum iteration."<<endl;
	xmin=x;
	return fx;
}

double sgn(double a)
{
	if(a<0.0) return -1.0;
	else return 1.0;
}


