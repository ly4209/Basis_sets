#include<cmath>
#include<cstdio>
#include<cstdlib>
#include<string>
#include<iostream>
#include"myheader.h"
#include"shared.h"
#include"nrutil.h"
#include"chi.h"
using namespace std;

double phi(int A,struct evector B)
{
	double v=0.0;
	int i;
	for(i=0;i<nbasis;i++)
	{
		//v+=c[i][A]*chi(basis[i],B); //this is old 31d
		//v+=c[i][A]*chi_tzv(basis[i],B);
		//v+=c[i][A]*chi_31dp(basis[i],B); //this includes 31,31d,31dp
	   // v+=c[i][A]*chi_311d(basis[i],B);   //this includes 311,311d
		//v+=c[i][A]*chi_31dddp(basis[i],B);   //this includes 31++dp,31+d,31++d
		v+=c[i][A]*chi_31ddp(basis[i],B);   //this includes 31+dp
		//v+=c[i][A]*chi_311dddp(basis[i],B); //this is 311++dp, includes 311+d,311++d
		//v+=c[i][A]*chi_311ddp(basis[i],B); //this is 311+dp
	}
	return v;
}
 
double phibeta(int A,struct evector B)
{
	double v=0.0;
	int i;
	for(i=0;i<nbasis;i++)
	{
		v+=cbeta[i][A]*chi(basis[i],B);		
	}
	return v;
}


double chi(struct basis_function A,struct evector B)
{
	double v=0.0;
	struct evector R;
	double R2;
	R=vecsub(B,nucleus[(A).centre-1].r);
	R2=(R.x*R.x+R.y*R.y+R.z*R.z);

	switch((A).number)
	{
	case 1:
	switch((A).index)
		{
		case 1:
		v=0.214935*exp(-18.731137*R2);
		v+=0.364571*exp(-2.825394*R2);
		v+=0.415051*exp(-0.640122*R2);
		return v;

		case 2:
		v=0.181381*exp(-0.161278*R2);
		return v;
		}

	case 2:  //Helium 
	switch((A).index)
		{
	    case 1: //valence S function 
		v=0.441486*exp(-38.421634*R2);
		v+=0.693897*exp(-5.778030*R2);
		v+=0.664992*exp(-1.241774*R2);
		return v;

		case 2: //extravalence S function 
		v=0.287431*exp(-0.297964*R2);
		return v;
		}

	case 3: //LITHIUM 
	switch((A).index)
		{
		case 1: //core S function 
		v = 0.194857*exp(-642.418915*R2);
		v += 0.356504*exp(-96.798515*R2);
		v += 0.561488*exp(-22.091121*R2);
		v += 0.688363*exp(-6.201070*R2);
		v += 0.549811*exp(-1.935118*R2);
		v += 0.175506*exp(-0.636736*R2);
		return v;

		case 2: //valence S function 
		v = -0.047089*exp(-2.324918*R2);
		v += -0.096657*exp(-0.632430*R2);
		v += 0.115179*exp(-0.079053*R2);
		return v;

		case 3: //valence X function 
		v = 0.036590*exp(-2.324918*R2);
		v += 0.113359*exp(-0.632430*R2);
		v += 0.056486*exp(-0.079053*R2);
		v *= R.x;
		return v;

		case 4: //valence Y function 
		v = 0.036590*exp(-2.324918*R2);
		v += 0.113359*exp(-0.632430*R2);
		v += 0.056486*exp(-0.079053*R2);
		v *= R.y;
		return v;

		case 5: //valence Z function 
		v = 0.036590*exp(-2.324918*R2);
		v += 0.113359*exp(-0.632430*R2);
		v += 0.056486*exp(-0.079053*R2);
		v *= R.z;
		return v;

		case 6: //extravalence S function 
		v = 0.058856*exp(-0.035962*R2);
		return v;

		case 7: //extravalence X function 
		v = 0.022323*exp(-0.035962*R2);
		v *= R.x;
		return v;

		case 8: //extravalence Y function 
		v = 0.022323*exp(-0.035962*R2);
		v *= R.y;
		return v;

		case 9: //extravalence Z function 
		v = 0.022323*exp(-0.035962*R2);
		v *= R.z;
		return v;

		case 10: //XX function 
		v = 0.098449*exp(-0.2000000*R2);
		v *= R.x*R.x;
		return v;
		
		case 11: //YY function 
		v = 0.098449*exp(-0.2000000*R2);
		v *= R.y*R.y;
		return v;

		case 12: //ZZ function 
		v = 0.098449*exp(-0.2000000*R2);
		v *= R.z*R.z;
		return v;

		case 13: //XY function 
		v = 0.098449*exp(-0.2000000*R2);
		v *= R.x*R.y;
		return v;

		case 14: //XZ function 
		v = 0.098449*exp(-0.2000000*R2);
		v *= R.x*R.z;
		return v;

		case 15: //YZ function 
		v = 0.098449*exp(-0.2000000*R2);
		v *= R.y*R.z;
		return v;
		}

	case 4: //Beryllium 
	switch((A).index)
	{
	    case 1: //core S function 
		v=0.293925*exp(-1264.585690*R2);
		v+=0.540949*exp(-189.936806*R2);
		v+=0.865152*exp(-43.159089*R2);
		v+=1.096463*exp(-12.098663*R2);
		v+=0.911268*exp(-3.806323*R2);
		v+=0.304500*exp(-1.272890*R2);
		return v;

		case 2: //valence S function 
		v=-0.191928*exp(-3.196463*R2);
		v+=-0.131538*exp(-0.747813*R2);
		v+=0.271705*exp(-0.219966*R2);
		return v;

		case 3: //valence X function 
		v=0.341045*exp(-3.196463*R2);
		v+=0.259261*exp(-0.747813*R2);
		v+=0.170487*exp(-0.219966*R2);
		v*=R.x;
		return v;

		case 4: //valence Y function 
        v=0.341045*exp(-3.196463*R2);
		v+=0.259261*exp(-0.747813*R2);
		v+=0.170487*exp(-0.219966*R2);
		v*=R.y;
		return v;

		case 5: //valence Z function 
		v=0.341045*exp(-3.196463*R2);
		v+=0.259261*exp(-0.747813*R2);
		v+=0.170487*exp(-0.219966*R2);
		v*=R.z;
		return v;

		case 6://extravalence S function 
		v=0.109521*exp(-0.082310*R2);
		return v;

		case 7: //extravalence X function 
		v=0.062843*exp(-0.082310*R2);
		v*=R.x;
		return v;

        case 8: //extravalence Y function 
		v=0.062843*exp(-0.082310*R2);
		v*=R.y;
		return v;

		case 9: //extravalence Z function 
		v=0.062843*exp(-0.082310*R2);
		v*=R.z;
		return v;

		case 10: //XX function 
		v=0.331142*exp(-0.400000*R2);
		v*=R.x*R.x;
		return v;

        case 11: //YY function 
		v=0.331142*exp(-0.400000*R2);
		v*=R.y*R.y;
		return v;

		case 12: //ZZ function 
		v=0.331142*exp(-0.400000*R2);
		v*=R.z*R.z;
		return v;

		case 13: //XY function 
		v=0.331142*exp(-0.400000*R2);
		v*=R.x*R.y;
		return v;

		case 14: //XZ function 
		v=0.331142*exp(-0.400000*R2);
		v*=R.x*R.z;
		return v;

		case 15: //YZ function 
		v=0.331142*exp(-0.400000*R2);
		v*=R.y*R.z;
		return v;
	}


	case 5:     //Boron 
	switch((A).index)
	{
		case 1: //core S function 
		v = 0.408026*exp(-2068.3882250*R2);
		v += 0.751576*exp(-310.649570*R2);
		v += 1.208381*exp(-70.683033*R2);
		v += 1.559450*exp(-19.861080*R2);
		v += 1.323639*exp(-6.299305*R2);
		v += 0.456207*exp(-2.127027*R2);
		return v;

		case 2: //valence S function 
		v = -0.297970*exp(-4.727941*R2);
		v += -0.106227*exp(-1.190338*R2);
		v += 0.374105*exp(-0.359412*R2);
		return v;

		case 3: //valence X function 
		v = 0.741324*exp(-4.727941*R2);
		v += 0.545585*exp(-1.190338*R2);
		v += 0.294908*exp(-0.359412*R2);
		v *= R.x;
		return v;

		case 4: //valence Y function 
		v = 0.741324*exp(-4.727941*R2);
		v += 0.545585*exp(-1.190338*R2);
		v += 0.294908*exp(-0.359412*R2);
		v *= R.y;
		return v;

		case 5: //valence Z function 
	    v = 0.741324*exp(-4.727941*R2);
		v += 0.545585*exp(-1.190338*R2);
		v += 0.294908*exp(-0.359412*R2);
		v *= R.z;
		return v;

		case 6: //extravalence S function 
		v = 0.151399*exp(-0.126751*R2);
		return v;

		case 7: //extravalence X function 
		v = 0.107803*exp(-0.126751*R2);
		v *= R.x;
		return v;

		case 8: //extravalence Y function 
		v = 0.107803*exp(-0.126751*R2);
		v *= R.y;
		return v;

		case 9: //extravalence Z function 
		v = 0.107803*exp(-0.126751*R2);
		v *= R.z;
		return v;

		case 10: //XX function 
		v = 0.673247*exp(-0.600000*R2);
		v *= R.x*R.x;
		return v;
		
		case 11: //YY function 
		v = 0.673247*exp(-0.600000*R2);
		v *= R.y*R.y;
		return v;

		case 12: //ZZ function 
		v = 0.673247*exp(-0.600000*R2);
		v *= R.z*R.z;
		return v;

		case 13: //XY function 
		v = 0.673247*exp(-0.600000*R2);
		v *= R.x*R.y;
		return v;

		case 14: //XZ function 
		v = 0.673247*exp(-0.600000*R2);
		v *= R.x*R.z;
		return v;

		case 15: //YZ function 
		v = 0.673247*exp(-0.600000*R2);
		v *= R.y*R.z;
		return v;
	}

	case 6: //CARBON 
	switch((A).index)
		{
		case 1: //core S function 
		v = 0.536345*exp(-3047.524880*R2);
		v += 0.989452*exp(-457.369518*R2);
		v += 1.597283*exp(-103.948685*R2);
		v += 2.079187*exp(-29.210155*R2);
		v += 1.774174*exp(-9.286663*R2);
		v += 0.612580*exp(-3.163927*R2);
		return v;

		case 2: //valence S function 
		v = -0.399556*exp(-7.868272*R2);
		v += -0.184155*exp(-1.881289*R2);
		v += 0.516390*exp(-0.544249*R2);
		return v;

		case 3: //valence X function 
		v = 1.296082*exp(-7.868272*R2);
		v += 0.993754*exp(-1.881289*R2);
		v += 0.495953*exp(-0.544249*R2);
		v *= R.x;
		return v;

		case 4: //valence Y function 
		v = 1.296082*exp(-7.868272*R2);
		v += 0.993754*exp(-1.881289*R2);
		v += 0.495953*exp(-0.544249*R2);
		v *= R.y;
		return v;

		case 5: //valence Z function 
		v = 1.296082*exp(-7.868272*R2);
		v += 0.993754*exp(-1.881289*R2);
		v += 0.495953*exp(-0.544249*R2);
		v *= R.z;
		return v;

		case 6: //extravalence S function 
		v = 0.187618*exp(-0.168714*R2);
		return v;

		case 7: //extravalence X function 
		v = 0.154128*exp(-0.168714*R2);
		v *= R.x;
		return v;

		case 8: //extravalence Y function 
		v = 0.154128*exp(-0.168714*R2);
		v *= R.y;
		return v;

		case 9: //extravalence Z function 
		v = 0.154128*exp(-0.168714*R2);
		v *= R.z;
		return v;

		case 10: //XX function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.x*R.x;
		return v;
		
		case 11: //YY function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.y*R.y;
		return v;

		case 12: //ZZ function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.z*R.z;
		return v;

		case 13: //XY function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.x*R.y;
		return v;

		case 14: //XZ function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.x*R.z;
		return v;

		case 15: //YZ function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.y*R.z;
		return v;
		}

    case 7: //NITROGEN 
	switch((A).index)
		{
		case 1: //core S function 
		v = 0.678998*exp(-4173.511460*R2);
		v += 1.250431*exp(-627.457911*R2);
		v +=  2.020356*exp(-142.902093*R2);
		v +=  2.644212*exp(-40.234329*R2);
		v += 2.265005*exp(-12.820213*R2);
		v += 0.779188*exp(-4.390437*R2);
		return v;

		case 2: //valence S function 
		v = -0.515875*exp(-11.626362*R2);
		v += -0.255023*exp(-2.716280*R2);
		v += 0.672735*exp(-0.772218*R2);
		return v;

		case 3: //valence X function 
		v = 2.068052*exp(-11.626362*R2);
		v += 1.610011*exp(-2.716280*R2);
		v += 0.764490*exp(-0.772218*R2);
		v *= R.x;
		return v;

		case 4: //valence Y function 
		v = 2.068052*exp(-11.626362*R2);
		v += 1.610011*exp(-2.716280*R2);
		v += 0.764490*exp(-0.772218*R2);
		v *= R.y;
		return v;

		case 5: //valence Z function 
		v = 2.068052*exp(-11.626362*R2);
		v += 1.610011*exp(-2.716280*R2);
		v += 0.764490*exp(-0.772218*R2);
		v *= R.z;
		return v;

		case 6: //extravalence S function 
		v = 0.222695*exp(-0.212031*R2);
		return v;

		case 7: //extravalence X function 
		v = 0.205088*exp(-0.212031*R2);
		v *= R.x;
		return v;

		case 8: //extravalence Y function 
		v = 0.205088*exp(-0.212031*R2);
		v *= R.y;
		return v;

		case 9: //extravalence Z function 
		v = 0.205088*exp(-0.212031*R2);
		v *= R.z;
		return v;
		

		case 10: //XX function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.x*R.x;
		return v;
		
		case 11: //YY function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.y*R.y;
		return v;

		case 12: //ZZ function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.z*R.z;
		return v;

		case 13: //XY function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.x*R.y;
		return v;

		case 14: //XZ function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.x*R.z;
		return v;

		case 15: //YZ function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.y*R.z;
		return v;
		}

    case 8: //OXYGEN 
	switch((A).index)
		{
		case 1: //core S function 
		v = 0.831724*exp(-5484.671660*R2);
		v += 1.530816*exp(-825.234946*R2);
		v +=  2.477149*exp(-188.046958*R2);
		v +=  3.256281*exp(-52.964500*R2);
		v += 2.792893*exp(-16.897570*R2);
		v += 0.954938*exp(-5.799635*R2);
		return v;

		case 2: //valence S function 
		v = -0.617934*exp(-15.539616*R2);
		v += -0.275721*exp(-3.599934*R2);
		v += 0.814208*exp(-1.013762*R2);
		return v;

		case 3: //valence X function 
		v = 3.116944*exp(-15.539616*R2);
		v +=  2.401438*exp(-3.599934*R2);
		v += 1.054360*exp(-1.013762*R2);
		v *= R.x;
		return v;

		case 4: //valence Y function 
		v = 3.116944*exp(-15.539616*R2);
		v +=  2.401438*exp(-3.599934*R2);
		v += 1.054360*exp(-1.013762*R2);
		v *= R.y;
		return v;

		case 5: //valence Z function 
		v = 3.116944*exp(-15.539616*R2);
		v +=  2.401438*exp(-3.599934*R2);
		v += 1.054360*exp(-1.013762*R2);
		v *= R.z;
		return v;

		case 6: //extravalence S function 
		v = 0.266956*exp(-0.270006*R2);
		return v;

		case 7: //extravalence X function 
		v = 0.277432*exp(-0.270006*R2);
		v *= R.x;
		return v;

		case 8: //extravalence Y function 
		v = 0.277432*exp(-0.270006*R2);
		v *= R.y;
		return v;

		case 9: //extravalence Z function 
		v = 0.277432*exp(-0.270006*R2);
		v *= R.z;
		return v;
		

		case 10: //XX function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.x*R.x;
		return v;
		
		case 11: //YY function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.y*R.y;
		return v;

		case 12: //ZZ function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.z*R.z;
		return v;

		case 13: //XY function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.x*R.y;
		return v;

		case 14: //XZ function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.x*R.z;
		return v;

		case 15: //YZ function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.y*R.z;
		return v;
		}

    case 9: //FLUORINE 
	switch((A).index)
		{
		case 1: //core S function 
		v = 0.992643*exp(-7001.713090*R2);
		v += 1.831228*exp(-1051.366090*R2);
		v +=  2.966112*exp(-239.285690*R2);
		v +=  3.909261*exp(-67.397445*R2);
		v += 3.355897*exp(-21.519957*R2);
		v += 1.140707*exp(-7.403101*R2);
		return v;

		case 2: //valence S function 
		v = -0.754511*exp(-20.847953*R2);
		v += -0.338921*exp(-4.808308*R2);
		v += 1.004155*exp(-1.344070*R2);
		return v;

		case 3: //valence X function 
		v = 4.548378*exp(-20.847953*R2);
		v += 3.510720*exp(-4.808308*R2);
		v += 1.490346*exp(-1.344070*R2);
		v *= R.x;
		return v;

		case 4: //valence Y function 
		v = 4.548378*exp(-20.847953*R2);
		v += 3.510720*exp(-4.808308*R2);
		v += 1.490346*exp(-1.344070*R2);
		v *= R.y;
		return v;

		case 5: //valence Z function 
		v = 4.548378*exp(-20.847953*R2);
		v += 3.510720*exp(-4.808308*R2);
		v += 1.490346*exp(-1.344070*R2);
		v *= R.z;
		return v;

		case 6: //extravalence S function 
		v = 0.329959*exp(-0.358151*R2);
		return v;

		case 7: //extravalence X function 
		v = 0.394933*exp(-0.358151*R2);
		v *= R.x;
		return v;

		case 8: //extravalence Y function 
		v = 0.394933*exp(-0.358151*R2);
		v *= R.y;
		return v;

		case 9: //extravalence Z function 
		v = 0.394933*exp(-0.358151*R2);
		v *= R.z;
		return v;

                case 10: //XX function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.x*R.x;
		return v;
		
		case 11: //YY function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.y*R.y;
		return v;

		case 12: //ZZ function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.z*R.z;
		return v;

		case 13: //XY function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.x*R.y;
		return v;

		case 14: //XZ function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.x*R.z;
		return v;

		case 15: //YZ function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.y*R.z;
		return v;
		}

    case 10: //NEON 
	switch((A).index)
		{
		case 1: //core S function 
		v = 1.181086*exp(-8425.851530*R2);
		v +=  2.171892*exp(-1268.519400*R2);
		v +=  3.508009*exp(-289.621414*R2);
		v +=  4.604068*exp(-81.859004*R2);
		v += 3.909700*exp(-26.251508*R2);
		v += 1.300415*exp(-9.094721*R2);
		return v;

		case 2: //valence S function 
		v = -0.892489*exp(-26.532131*R2);
		v += -0.404428*exp(-6.101755*R2);
		v += 1.194685*exp(-1.696272*R2);
		return v;

		case 3: //valence X function 
		v =  6.172229*exp(-26.532131*R2);
		v += 4.777738*exp(-6.101755*R2);
		v += 1.986579*exp(-1.696272*R2);
		v *= R.x;
		return v;

		case 4: //valence Y function 
		v =  6.172229*exp(-26.532131*R2);
		v += 4.777738*exp(-6.101755*R2);
		v += 1.986579*exp(-1.696272*R2);
		v *= R.y;
		return v;

		case 5: //valence Z function 
		v =  6.172229*exp(-26.532131*R2);
		v += 4.777738*exp(-6.101755*R2);
		v += 1.986579*exp(-1.696272*R2);
		v *= R.z;
		return v;

		case 6: //extravalence S function 
		v = 0.388847*exp(-0.445819*R2);
		return v;

		case 7: //extravalence X function 
		v = 0.519264*exp(-0.445819*R2);
		v *= R.x;
		return v;

		case 8: //extravalence Y function 
		v = 0.519264*exp(-0.445819*R2);
		v *= R.y;
		return v;

		case 9: //extravalence Z function 
		v = 0.519264*exp(-0.445819*R2);
		v *= R.z;
		return v;

		case 10: //XX function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.x*R.x;
		return v;
		
		case 11: //YY function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.y*R.y;
		return v;

		case 12: //ZZ function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.z*R.z;
		return v;

		case 13: //XY function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.x*R.y;
		return v;

		case 14: //XZ function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.x*R.z;
		return v;

		case 15: //YZ function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.y*R.z;
		return v;
		}
		
  case 15: //P
    switch((A).index)
		{
		case 1: //core S function 
		v = 2.170359*exp(-19413.300000*R2);
		v += 4.010907*exp(-2909.420000*R2);
		v += 6.506317*exp(-661.364000*R2);
		v += 8.609470*exp(-185.759000*R2);
		v += 7.373069*exp(-59.194300*R2);
		v += 2.261991*exp(-20.031000*R2);
		return v;

		case 2: //subvalence S function 
		v = -0.156820*exp(-339.478000*R2);
		v += -0.693775*exp(-81.010100*R2);
		v += -0.953723*exp(-25.878000*R2);
		v += 0.372034*exp(-9.452210*R2);
		v += 1.160081*exp(-3.665660*R2);
		v += 0.383706*exp(-1.467460*R2);
		return v;

		case 3: //subvalence X function 
		v = 9.481104*exp(-339.478000*R2);
		v += 11.672425*exp(-81.010100*R2);
		v += 11.627075*exp(-25.878000*R2);
		v += 8.017143*exp(-9.452210*R2);
		v += 3.260096*exp(-3.665660*R2);
		v += 0.549278*exp(-1.467460*R2);
		v *= R.x;
		return v;

		case 4: //subvalence Y function 
		v = 9.481104*exp(-339.478000*R2);
		v += 11.672425*exp(-81.010100*R2);
		v += 11.627075*exp(-25.878000*R2);
		v += 8.017143*exp(-9.452210*R2);
		v += 3.260096*exp(-3.665660*R2);
		v += 0.549278*exp(-1.467460*R2);
		v *= R.y;
		return v;

		case 5: //subvalence Z function 
		v = 9.481104*exp(-339.478000*R2);
		v += 11.672425*exp(-81.010100*R2);
		v += 11.627075*exp(-25.878000*R2);
		v += 8.017143*exp(-9.452210*R2);
		v += 3.260096*exp(-3.665660*R2);
		v += 0.549278*exp(-1.467460*R2);
		v *= R.z;
		return v;

		case 6: //valence S function 
		v = -0.367034*exp(-2.156230*R2);
		v += 0.018851*exp(-0.748997*R2);
		v += 0.299120*exp(-0.283145*R2);
		return v;

		case 7: //valence X function 
		v = -0.066166*exp(-2.156230*R2);
		v += 0.272197*exp(-0.748997*R2);
		v += 0.231235*exp(-0.283145*R2);
		v *= R.x;
		return v;

		case 8: //valence Y function 
		v = -0.066166*exp(-2.156230*R2);
		v += 0.272197*exp(-0.748997*R2);
		v += 0.231235*exp(-0.283145*R2);
		v *= R.y;
		return v;

		case 9: //valence Z function 
		v = -0.066166*exp(-2.156230*R2);
		v += 0.272197*exp(-0.748997*R2);
		v += 0.231235*exp(-0.283145*R2);
		v *= R.z;
		return v;


		case 10: //extravalence S function 
		v = 0.126579*exp(-0.099832*R2);
		return v;

		case 11: //extravalence X function 
		v =0.079988*exp(-0.099832*R2);
		v *= R.x;
		return v;

		case 12: //extravalence Y function 
		v =0.079988*exp(-0.099832*R2);
		v *= R.y;
		return v;

		case 13: //extravalence Z function 
		v =0.079988*exp(-0.099832*R2);
		v *= R.z;
		return v;

		case 14: //XX function 
		v = 0.578155*exp(-0.550000*R2);
		v *= R.x*R.x;
		return v;
		
		case 15: //YY function 
		v = 0.578155*exp(-0.550000*R2);
		v *= R.y*R.y;
		return v;

		case 16: //ZZ function 
		v = 0.578155*exp(-0.550000*R2);
		v *= R.z*R.z;
		return v;

		case 17: //XY function 
		v = 0.578155*exp(-0.550000*R2);
		v *= R.x*R.y;
		return v;

		case 18: //XZ function 
		v = 0.578155*exp(-0.550000*R2);
		v *= R.x*R.z;
		return v;

		case 19: //YZ function 
		v = 0.578155*exp(-0.550000*R2);
		v *= R.y*R.z;
		return v;

		}


	case 16: //SULFUR 
	switch((A).index)
		{
		case 1: //core S function 
		v = 2.399732*exp(-21917.100000*R2);
		v += 4.417299*exp(-3301.490000*R2);
		v += 7.148435*exp(-754.146000*R2);
		v += 9.467111*exp(-212.711000*R2);
		v += 8.155775*exp(-67.989600*R2);
		v += 2.534816*exp(-23.051500*R2);
		return v;

		case 2: //subvalence S function 
		v = -0.158204*exp(-423.735000*R2);
		v += -0.718089*exp(-100.710000*R2);
		v += -1.090665*exp(-32.159900*R2);
		v += 0.254639*exp(-11.807900*R2);
		v += 1.332545*exp(-4.631100*R2);
		v += 0.518623*exp(-1.870250*R2);
		return v;

		case 3: //subvalence X function 
		v = 11.128639*exp(-423.735000*R2);
		v += 13.952582*exp(-100.710000*R2);
		v += 14.240794*exp(-32.159900*R2);
		v += 10.208827*exp(-11.807900*R2);
		v += 4.385313*exp(-4.631100*R2);
		v += 0.798226*exp(-1.870250*R2);
		v *= R.x;
		return v;

		case 4: //subvalence Y function 
		v = 11.128639*exp(-423.735000*R2);
		v += 13.952582*exp(-100.710000*R2);
		v += 14.240794*exp(-32.159900*R2);
		v += 10.208827*exp(-11.807900*R2);
		v += 4.385313*exp(-4.631100*R2);
		v += 0.798226*exp(-1.870250*R2);
		v *= R.y;
		return v;

		case 5: //subvalence Z function 
		v = 11.128639*exp(-423.735000*R2);
		v += 13.952582*exp(-100.710000*R2);
		v += 14.240794*exp(-32.159900*R2);
		v += 10.208827*exp(-11.807900*R2);
		v += 4.385313*exp(-4.631100*R2);
		v += 0.798226*exp(-1.870250*R2);
		v *= R.z;
		return v;

		case 6: //valence S function 
		v = -0.367034*exp(-2.615840*R2);
		v += 0.044907*exp(-0.922167*R2);
		v += 0.335582*exp(-0.341287*R2);
		return v;

		case 7: //valence X function 
		v = -0.367034*exp(-2.615840*R2);
		v += 0.044907*exp(-0.922167*R2);
		v += 0.335582*exp(-0.341287*R2);
		v *= R.x;
		return v;

		case 8: //valence Y function 
		v =  -0.068808*exp(-2.615840*R2);
		v += 0.399652*exp(-0.922167*R2);
		v += 0.280536*exp(-0.341287*R2);
		v *= R.y;
		return v;

		case 9: //valence Z function 
		v =  -0.068808*exp(-2.615840*R2);
		v += 0.399652*exp(-0.922167*R2);
		v += 0.280536*exp(-0.341287*R2);
		v *= R.z;
		return v;


		case 10: //extravalence S function 
		v = 0.142730*exp(-0.117167*R2);
		return v;

		case 11: //extravalence X function 
		v =0.097712*exp(-0.117167*R2);
		v *= R.x;
		return v;

		case 12: //extravalence Y function 
		v =0.097712*exp(-0.117167*R2);
		v *= R.y;
		return v;

		case 13: //extravalence Z function 
		v =0.097712*exp(-0.117167*R2);
		v *= R.z;
		return v;

		case 14: //XX function 
		v = 0.774476*exp(-0.650000*R2);
		v *= R.x*R.x;
		return v;
		
		case 15: //YY function 
		v = 0.774476*exp(-0.650000*R2);
		v *= R.y*R.y;
		return v;

		case 16: //ZZ function 
		v = 0.774476*exp(-0.650000*R2);
		v *= R.z*R.z;
		return v;

		case 17: //XY function 
		v = 0.774476*exp(-0.650000*R2);
		v *= R.x*R.y;
		return v;

		case 18: //XZ function 
		v = 0.774476*exp(-0.650000*R2);
		v *= R.x*R.z;
		return v;

		case 19: //YZ function 
		v = 0.774476*exp(-0.650000*R2);
		v *= R.y*R.z;
		return v;

		}

	case 17: //CHLORINE 
	switch((A).index)
		{
		case 1: //core S function 
		v = 2.611296*exp(-25180.100000*R2);
		v += 4.822217*exp(-3780.350000*R2);
		v += 7.823932*exp(-860.474000*R2);
		v += 10.388253*exp(-242.145000*R2);
		v += 8.977789*exp(-77.334900*R2);
		v += 2.808761*exp(-26.247000*R2);
		return v;

		case 2: //subvalence S function 
		v = -0.170987*exp(-491.765000*R2);
		v += -0.778641*exp(-116.984000*R2);
		v += -1.213271*exp(-37.415300*R2);
		v += 0.229508*exp(-13.783400*R2);
		v += 1.498690*exp(-5.452150*R2);
		v += 0.604202*exp(-2.225880*R2);
		return v;

		case 3: //subvalence X function 
		v = 13.168757*exp(-491.765000*R2);
		v += 16.626258*exp(-116.984000*R2);
		v += 17.131445*exp(-37.415300*R2);
		v += 12.414939*exp(-13.783400*R2);
		v += 5.385835*exp(-5.452150*R2);
		v += 0.977199*exp(-2.225880*R2);
		v *= R.x;
		return v;

		case 4: //subvalence Y function 
		v = 13.168757*exp(-491.765000*R2);
		v += 16.626258*exp(-116.984000*R2);
		v += 17.131445*exp(-37.415300*R2);
		v += 12.414939*exp(-13.783400*R2);
		v += 5.385835*exp(-5.452150*R2);
		v += 0.977199*exp(-2.225880*R2);
		v *= R.y;
		return v;

		case 5: //subvalence Z function 
		v = 13.168757*exp(-491.765000*R2);
		v += 16.626258*exp(-116.984000*R2);
		v += 17.131445*exp(-37.415300*R2);
		v += 12.414939*exp(-13.783400*R2);
		v += 5.385835*exp(-5.452150*R2);
		v += 0.977199*exp(-2.225880*R2);
		v *= R.z;
		return v;

		case 6: //valence S function 
		v = -0.428060*exp(-3.186490*R2);
		v += 0.048564*exp(-1.144270*R2);
		v += 0.394476*exp(-0.420377*R2);
		return v;

		case 7: //valence S function 
		v = -0.086775*exp(-3.186490*R2);
		v += 0.545848*exp(-1.144270*R2);
		v += 0.358735*exp(-0.420377*R2);
		v *= R.x;
		return v;

		case 8: //valence S function 
		v = -0.086775*exp(-3.186490*R2);
		v += 0.545848*exp(-1.144270*R2);
		v += 0.358735*exp(-0.420377*R2);
		v *= R.y;
		return v;

		case 9: //valence S function 
		v = -0.086775*exp(-3.186490*R2);
		v += 0.545848*exp(-1.144270*R2);
		v += 0.358735*exp(-0.420377*R2);
		v *= R.z;
		return v;


		case 10: //extravalence S function 
		v = 0.165436*exp(-0.142657*R2);
		return v;

		case 11: //extravalence X function 
		v = 0.124970*exp(-0.142657*R2);
		v *= R.x;
		return v;

		case 12: //extravalence Y function 
		v = 0.124970*exp(-0.142657*R2);
		v *= R.y;
		return v;

		case 13: //extravalence Z function 
		v = 0.124970*exp(-0.142657*R2);
		v *= R.z;
		return v;
   
 		case 14: //XX function 
		v = 0.994871*exp(-0.750000*R2);
		v *= R.x*R.x;
		return v;
		
		case 15: //YY function 
		v = 0.994871*exp(-0.750000*R2);
		v *= R.y*R.y;
		return v;

		case 16: //ZZ function 
		v = 0.994871*exp(-0.750000*R2);
		v *= R.z*R.z;
		return v;

		case 17: //XY function 
		v = 0.994871*exp(-0.750000*R2);
		v *= R.x*R.y;
		return v;

		case 18: //XZ function 
		v = 0.994871*exp(-0.750000*R2);
		v *= R.x*R.z;
		return v;

		case 19: //YZ function 
		v = 0.994871*exp(-0.750000*R2);
		v *= R.y*R.z;
		return v;
		}

	case 18: //Ar 
	switch((A).index)
		{
		case 1: //core S function 
		v = 2.842040*exp(-28348.300000*R2);
		v += 5.247328*exp(-4257.620000*R2);
		v += 8.510279*exp(-969.857000*R2);
		v += 11.314439*exp(-273.263000*R2);
		v += 9.821320*exp(-87.369500*R2);
		v += 3.100361*exp(-29.686700*R2);
		return v;

		case 2: //subvalence S function 
		v = -0.180952*exp(-575.891000*R2);
		v += -0.829030*exp(-136.816000*R2);
		v += -1.345037*exp(-43.809800*R2);
		v += 0.159483*exp(-16.209400*R2);
		v += 1.668261*exp(-6.460840*R2);
		v += 0.723630*exp(-2.651140*R2);
		return v;

		case 3: //subvalence X function 
		v = 15.307645*exp(-575.891000*R2);
		v += 19.496086*exp(-136.816000*R2);
		v += 20.318020*exp(-43.809800*R2);
		v += 14.998107*exp(-16.209400*R2);
		v += 6.679030*exp(-6.460840*R2);
		v += 1.237480*exp(-2.651140*R2);
		v *= R.x;
		return v;

		case 4: //subvalence Y function 
		v = 15.307645*exp(-575.891000*R2);
		v += 19.496086*exp(-136.816000*R2);
		v += 20.318020*exp(-43.809800*R2);
		v += 14.998107*exp(-16.209400*R2);
		v += 6.679030*exp(-6.460840*R2);
		v += 1.237480*exp(-2.651140*R2);
		v *= R.y;
		return v;

		case 5: //subvalence Z function 
		v = 15.307645*exp(-575.891000*R2);
		v += 19.496086*exp(-136.816000*R2);
		v += 20.318020*exp(-43.809800*R2);
		v += 14.998107*exp(-16.209400*R2);
		v += 6.679030*exp(-6.460840*R2);
		v += 1.237480*exp(-2.651140*R2);
		v *= R.z;
		return v;

		case 6: //valence S function 
		v = -0.501676*exp(-3.860280*R2);
		v += 0.034934*exp(-1.413730*R2);
		v += 0.469305*exp(-0.516646*R2);
		return v;

		case 7: //valence X function 
		v = -0.122786*exp(-3.860280*R2);
		v += 0.713359*exp(-1.413730*R2);
		v += 0.464513*exp(-0.516646*R2);
		v *= R.x;
		return v;

		case 8: //valence Y function 
		v = -0.122786*exp(-3.860280*R2);
		v += 0.713359*exp(-1.413730*R2);
		v += 0.464513*exp(-0.516646*R2);
		v *= R.y;
		return v;

		case 9: //valence Z function 
		v = -0.122786*exp(-3.860280*R2);
		v += 0.713359*exp(-1.413730*R2);
		v += 0.464513*exp(-0.516646*R2);
		v *= R.z;
		return v;


		case 10: //extravalence S function 
		v = 0.191916*exp(-0.173888*R2);
		return v;

		case 11: //extravalence X function 
		v = 0.160058*exp(-0.173888*R2);
		v *= R.x;
		return v;

		case 12: //extravalence Y function 
		v = 0.160058*exp(-0.173888*R2);
		v *= R.y;
		return v;

		case 13: //extravalence Z function 
		v = 0.160058*exp(-0.173888*R2);
		v *= R.z;
		return v;
   
 		case 14: //XX function 
		v = 1.238490*exp(-0.850000*R2);
		v *= R.x*R.x;
		return v;
		
		case 15: //YY function 
		v = 1.238490*exp(-0.850000*R2);
		v *= R.y*R.y;
		return v;

		case 16: //ZZ function 
		v = 1.238490*exp(-0.850000*R2);
		v *= R.z*R.z;
		return v;

		case 17: //XY function 
		v = 1.238490*exp(-0.850000*R2);
		v *= R.x*R.y;
		return v;

		case 18: //XZ function 
		v = 1.238490*exp(-0.850000*R2);
		v *= R.x*R.z;
		return v;

		case 19: //YZ function 
		v = 1.238490*exp(-0.850000*R2);
		v *= R.y*R.z;
		return v;
		}
   
   case 24: //Cr 
	switch((A).index)
		{
		case 1: //core S function 
		v = 4.345911*exp(-51789.810000*R2);
		v += 8.029781*exp(-7776.849000*R2);
		v += 13.051735*exp(-1771.385000*R2);
		v += 17.484684*exp(-499.158800*R2);
		v += 15.383255*exp(-159.798200*R2);
		v += 4.983823*exp(-54.470210*R2);
		return v;

		case 2: //sub1valence S function 
		v = 0.318690*exp(-1064.328000*R2);
		v += 1.445377*exp(-253.213800*R2);
		v += 2.420617*exp(-81.609240*R2);
		v += -0.297886*exp(-30.481930*R2);
		v += -2.888260*exp(-12.294390*R2);
		v += -1.084661*exp(-5.037722*R2);
		return v;

		case 3: //sub1valence X function 
		v = 34.548592*exp(-1064.328000*R2);
		v += 44.700628*exp(-253.213800*R2);
		v += 47.218765*exp(-81.609240*R2);
		v += 35.210270*exp(-30.481930*R2);
		v += 15.188705*exp(-12.294390*R2);
		v += 2.270403*exp(-5.037722*R2);
		v *= R.x;
		return v;

		case 4: //sub1valence Y function 
		v = 34.548592*exp(-1064.328000*R2);
		v += 44.700628*exp(-253.213800*R2);
		v += 47.218765*exp(-81.609240*R2);
		v += 35.210270*exp(-30.481930*R2);
		v += 15.188705*exp(-12.294390*R2);
		v += 2.270403*exp(-5.037722*R2);
		v *= R.y;
		return v;

		case 5: //sub1valence Z function 
		v = 34.548592*exp(-1064.328000*R2);
		v += 44.700628*exp(-253.213800*R2);
		v += 47.218765*exp(-81.609240*R2);
		v += 35.210270*exp(-30.481930*R2);
		v += 15.188705*exp(-12.294390*R2);
		v += 2.270403*exp(-5.037722*R2);
		v *= R.z;
		return v;

     case 6: //sub2valence S function 
		v = -0.0402990*exp(-41.562910*R2);
		v += 0.365871*exp(-13.676270*R2);
		v += 0.681744*exp(-5.844390*R2);
		v += -0.412272*exp(-2.471609*R2);
		v += -0.537502*exp(-1.028308*R2);
    v += -0.070747*exp(-0.407250*R2);
		return v;

		case 7: //sub2valence X function 
		v = -1.011237*exp(-41.562910*R2);
		v += -1.052108*exp(-13.676270*R2);
		v += 0.753857*exp(-5.844390*R2);
		v += 1.730283*exp(-2.471609*R2);
		v += 0.745072*exp(-1.028308*R2);
    v += 0.083021*exp(-0.407250*R2);
		v *= R.x;
		return v;

		case 8: //sub2valence Y function 
		v = -1.011237*exp(-41.562910*R2);
		v += -1.052108*exp(-13.676270*R2);
		v += 0.753857*exp(-5.844390*R2);
		v += 1.730283*exp(-2.471609*R2);
		v += 0.745072*exp(-1.028308*R2);
    v += 0.083021*exp(-0.407250*R2);
		v *= R.y;
		return v;

		case 9: //sub2valence Z function 
		v = -1.011237*exp(-41.562910*R2);
		v += -1.052108*exp(-13.676270*R2);
		v += 0.753857*exp(-5.844390*R2);
		v += 1.730283*exp(-2.471609*R2);
		v += 0.745072*exp(-1.028308*R2);
    v += 0.083021*exp(-0.407250*R2);
		v *= R.z;
		return v;
   
		case 10: //valence S function 
		v = 0.058941*exp(-1.571464*R2);
		v += 0.145606*exp(-0.605580*R2);
		v += -0.143861*exp(-0.098561*R2);
		return v;

		case 11: //valence X function 
		v = -0.484061*exp(-1.571464*R2);
		v += 0.073144*exp(-0.605580*R2);
		v += 0.077282*exp(-0.098561*R2);
		v *= R.x;
		return v;

		case 12: //valence Y function 
		v = -0.484061*exp(-1.571464*R2);
		v += 0.073144*exp(-0.605580*R2);
		v += 0.077282*exp(-0.098561*R2);
		v *= R.y;
		return v;

		case 13: //valence Z function 
		v = -0.484061*exp(-1.571464*R2);
		v += 0.073144*exp(-0.605580*R2);
		v += 0.077282*exp(-0.098561*R2);
		v *= R.z;
		return v;

		case 14: //extravalence S function 
		v = 0.059465*exp(-0.036459*R2);
		return v;

		case 15: //extravalence X function 
		v = 0.022709*exp(-0.036459*R2);
		v *= R.x;
		return v;

		case 16: //extravalence Y function 
		v = 0.022709*exp(-0.036459*R2);
		v *= R.y;
		return v;

		case 17: //extravalence Z function 
		v = 0.022709*exp(-0.036459*R2);
		v *= R.z;
		return v;
   
 		case 18: //valence XX function 
		v = 23.318172*exp(-18.419300*R2);
    v += 9.849360*exp(-4.812661*R2);
    v += 2.227492*exp(-1.446447*R2);
		v *= R.x*R.x;
		return v;
		
		case 19: //valence YY function 
		v = 23.318172*exp(-18.419300*R2);
    v += 9.849360*exp(-4.812661*R2);
    v += 2.227492*exp(-1.446447*R2);
		v *= R.y*R.y;
		return v;

		case 20: //valence ZZ function 
		v = 23.318172*exp(-18.419300*R2);
    v += 9.849360*exp(-4.812661*R2);
    v += 2.227492*exp(-1.446447*R2);
		v *= R.z*R.z;
		return v;

		case 21: //valence XY function 
		v = 23.318172*exp(-18.419300*R2);
    v += 9.849360*exp(-4.812661*R2);
    v += 2.227492*exp(-1.446447*R2);
		v *= R.x*R.y;
		return v;

		case 22: //valence XZ function 
		v = 23.318172*exp(-18.419300*R2);
    v += 9.849360*exp(-4.812661*R2);
    v += 2.227492*exp(-1.446447*R2);
		v *= R.x*R.z;
		return v;

		case 23: //valence YZ function 
		v = 23.318172*exp(-18.419300*R2);
    v += 9.849360*exp(-4.812661*R2);
    v += 2.227492*exp(-1.446447*R2);
		v *= R.y*R.z;
		return v;
   
    case 24: //extravalence XX function 
		v = 0.331741*exp(-0.400413*R2);
		v *= R.x*R.x;
		return v;
		
		case 25: //extravalence YY function 
		v = 0.331741*exp(-0.400413*R2);
		v *= R.y*R.y;
		return v;

		case 26: //extravalence ZZ function 
		v = 0.331741*exp(-0.400413*R2);
		v *= R.z*R.z;
		return v;

		case 27: //extravalence XY function 
		v = 0.331741*exp(-0.400413*R2);
		v *= R.x*R.y;
		return v;

		case 28: //extravalence XZ function 
		v = 0.331741*exp(-0.400413*R2);
		v *= R.x*R.z;
		return v;

		case 29: //extravalence YZ function 
		v = 0.331741*exp(-0.400413*R2);
		v *= R.y*R.z;
		return v;
   
    case 30: // XXX function
    v = 0.891060*exp(-0.800000*R2);
    v *= R.x*R.x*R.x;
    return v;
    
    case 31: // YYY function
    v = 0.891060*exp(-0.800000*R2);
    v *= R.y*R.y*R.y;
    return v;
    
    case 32: // ZZZ function
    v = 0.891060*exp(-0.800000*R2);
    v *= R.z*R.z*R.z;
    return v;
    
    case 33: // XXY function
    v = 0.891060*exp(-0.800000*R2);
    v *= R.x*R.x*R.y;
    return v;
    
    case 34: // XXZ function
    v = 0.891060*exp(-0.800000*R2);
    v *= R.x*R.x*R.z;
    return v;
    
    case 35: // YYX function
    v = 0.891060*exp(-0.800000*R2);
    v *= R.y*R.y*R.x;
    return v;
    
    case 36: // YYZ function
    v = 0.891060*exp(-0.800000*R2);
    v *= R.y*R.y*R.z;
    return v;
    
    case 37: // ZZX function
    v = 0.891060*exp(-0.800000*R2);
    v *= R.z*R.z*R.x;
    return v;
    
    case 38: // ZZY function
    v = 0.891060*exp(-0.800000*R2);
    v *= R.z*R.z*R.y;
    return v;
    
    case 39: // XYZ function
    v = 0.891060*exp(-0.800000*R2);
    v *= R.x*R.y*R.z;
    return v;
		}
	cout<<"Basis does not exist"<<endl;
	getchar();
	break;
	}
return v;
}


double chi_tzv(struct basis_function A,struct evector B)  //tzv(2d,f;p)+
{
	double v=0.0;
	struct evector R;
	double R2;
	R=vecsub(B,nucleus[(A).centre-1].r);
	R2=(R.x*R.x+R.y*R.y+R.z*R.z);

	switch((A).number)
	{
	case 1:
	switch((A).index)
		{
		case 1:
		v=0.252601*exp(-33.640000*R2);
		v+=0.455952*exp(-5.058000*R2);
		v+=0.673739*exp(-1.147000*R2);
		return v;

		case 2:
		v=0.304012*exp(-0.321100*R2);
		return v;

		case 3:
        v=0.127973*exp(-0.101300*R2);
		return v;

		case 4: //Px
		v=1.425411*exp(-1.000000*R2);
		v*=R.x;
		return v;

		case 5: //Py
		v=1.425411*exp(-1.000000*R2);
		v*=R.x;
		return v;

		case 6: //Pz
		v=1.425411*exp(-1.000000*R2);
		v*=R.x;
		return v;
		}

	case 6: //CARBON 
	switch((A).index)
		{
		case 1: //core S function 
		v = 0.530969*exp(-9471.000000*R2);
		v += 1.013191*exp(-1398.000000*R2);
		v += 1.757155*exp(-307.500000*R2);
		v += 2.668159*exp(-84.540000*R2);
		v += 3.314939*exp(-26.910000*R2);
		v += 2.083539*exp(-9.409000*R2);
		return v;

		case 2: //valence S function 
		v = 0.949841*exp(-9.409000*R2);
		v += 1.427698*exp(-3.500000*R2);
		return v;

		case 3: //valence S function
		v=0.748753*exp(-1.068000*R2);
		return v;

		case 4: //valence S function
		v=0.358606*exp(-0.400200*R2);
		return v;

		case 5: //valence S function
		v=0.158819*exp(-0.135100*R2);
		return v;

		case 6: //valence X function 
		v = 1.322498*exp(-25.370000*R2);
		v += 1.303140*exp(-5.776000*R2);
		v += 1.001995*exp(-1.787000*R2);
		v += 0.564191*exp(-0.657700*R2);
		v *= R.x;
		return v;

		case 7: //valence Y function 
		v = 1.322498*exp(-25.370000*R2);
		v += 1.303140*exp(-5.776000*R2);
		v += 1.001995*exp(-1.787000*R2);
		v += 0.564191*exp(-0.657700*R2);
		v *= R.y;
		return v;

		case 8: //valence Z function 
		v = 1.322498*exp(-25.370000*R2);
		v += 1.303140*exp(-5.776000*R2);
		v += 1.001995*exp(-1.787000*R2);
		v += 0.564191*exp(-0.657700*R2);
		v *= R.z;
		return v;

		case 9: //valence X function 
		v = 0.249462*exp(-0.248000*R2);
		v *= R.x;
		return v;

		case 10: //valence Y function 
		v = 0.249462*exp(-0.248000*R2);
		v *= R.y;
		return v;

		case 11: //valence Z function 
		v = 0.249462*exp(-0.248000*R2);
		v *= R.z;
		return v;

		case 12: //valence X function 
		v = 0.071302*exp(-0.091060*R2);
		v *= R.x;
		return v;

		case 13: //valence Y function 
		v = 0.071302*exp(-0.091060*R2);
		v *= R.y;
		return v;

		case 14: //valence Z function 
    	v = 0.071302*exp(-0.091060*R2);
		v *= R.z;
		return v;

		case 15: //diffuse S function 
		v = 0.068236*exp(-0.043800*R2);
		return v;

		case 16: //diffuse X function 
		v = 0.068236*exp(-0.043800*R2);
		v *= R.x;
		return v;

		case 17: //diffuse Y function 
		v = 0.068236*exp(-0.043800*R2);
		v *= R.y;
		return v;

		case 18: //diffuse Z function 
		v = 0.068236*exp(-0.043800*R2);
		v *= R.z;
		return v;

		case 19: //XX function 
		v = 3.115615*exp(-1.440000*R2);
		v *= R.x*R.x;
		return v;
		
		case 20: //YY function 
		v = 3.115615*exp(-1.440000*R2);
		v *= R.y*R.y;
		return v;

		case 21: //ZZ function 
		v = 3.115615*exp(-1.440000*R2);
		v *= R.z*R.z;
		return v;

		case 22: //XY function 
		v = 3.115615*exp(-1.440000*R2);
		v *= R.x*R.y;
		return v;

		case 23: //XZ function 
		v = 3.115615*exp(-1.440000*R2);
		v *= R.x*R.z;
		return v;

		case 24: //YZ function 
		v = 3.115615*exp(-1.440000*R2);
		v *= R.y*R.z;
		return v;

		case 25: //XX function 
		v = 0.275384*exp(-0.360000*R2);
		v *= R.x*R.x;
		return v;
		
		case 26: //YY function 
		v = 0.275384*exp(-0.360000*R2);
		v *= R.y*R.y;
		return v;

		case 27: //ZZ function 
		v = 0.275384*exp(-0.360000*R2);
		v *= R.z*R.z;
		return v;

		case 28: //XY function 
		v = 0.275384*exp(-0.360000*R2);
		v *= R.x*R.y;
		return v;

		case 29: //XZ function 
		v = 0.275384*exp(-0.360000*R2);
		v *= R.x*R.z;
		return v;

		case 30: //YZ function 
		v = 0.275384*exp(-0.360000*R2);
		v *= R.y*R.z;
		return v;

		case 31: //XXX function
		v=0.891060*exp(-0.800000*R2);
		v*=R.x*R.x*R.x;
		return v;

		case 32: //YYY function
		v=0.891060*exp(-0.800000*R2);
		v*=R.y*R.y*R.y;
		return v;

		case 33: //ZZZ function
		v=0.891060*exp(-0.800000*R2);
		v*=R.z*R.z*R.z;
		return v;

		case 34: //XXY function
		v=0.891060*exp(-0.800000*R2);
		v*=R.x*R.x*R.y;
		return v;

		case 35: //XXZ function
		v=0.891060*exp(-0.800000*R2);
		v*=R.x*R.x*R.z;
		return v;

		case 36: //YYX function
		v=0.891060*exp(-0.800000*R2);
		v*=R.y*R.y*R.x;
		return v;

		case 37: //YYZ function
		v=0.891060*exp(-0.800000*R2);
		v*=R.y*R.y*R.z;
		return v;

		case 38: //ZZX function
		v=0.891060*exp(-0.800000*R2);
		v*=R.z*R.z*R.x;
		return v;

		case 39: //ZZY function
		v=0.891060*exp(-0.800000*R2);
		v*=R.z*R.z*R.y;
		return v;

		case 40: //XYZ function
		v=0.891060*exp(-0.800000*R2);
		v*=R.x*R.y*R.z;
		return v;
		}

	cout<<"Basis does not exist"<<endl;
	getchar();
	break;
	}
return v;
}


double chi_31dp(struct basis_function A,struct evector B)
{
	double v=0.0;
	struct evector R;
	double R2;
	R=vecsub(B,nucleus[(A).centre-1].r);
	R2=(R.x*R.x+R.y*R.y+R.z*R.z);

	switch((A).number)
	{
	case 1:
	switch((A).index)
		{
		case 1:
		v=0.214935*exp(-18.731137*R2);
		v+=0.364571*exp(-2.825394*R2);
		v+=0.415051*exp(-0.640122*R2);
		return v;

		case 2:
		v=0.181381*exp(-0.161278*R2);
		return v;

		case 3:
		v=1.605761*exp(-1.100000*R2);
		v *= R.x;
		return v;

		case 4:
		v=1.605761*exp(-1.100000*R2);
		v *= R.y;
		return v;

		case 5:
		v=1.605761*exp(-1.100000*R2);
		v *= R.z;
		return v;
		}


	case 3: //LITHIUM 
	switch((A).index)
		{
		case 1: //core S function 
		v = 0.194857*exp(-642.418915*R2);
		v += 0.356504*exp(-96.798515*R2);
		v += 0.561488*exp(-22.091121*R2);
		v += 0.688363*exp(-6.201070*R2);
		v += 0.549811*exp(-1.935118*R2);
		v += 0.175506*exp(-0.636736*R2);
		return v;

		case 2: //valence S function 
		v = -0.047089*exp(-2.324918*R2);
		v += -0.096657*exp(-0.632430*R2);
		v += 0.115179*exp(-0.079053*R2);
		return v;

		case 3: //valence X function 
		v = 0.036590*exp(-2.324918*R2);
		v += 0.113359*exp(-0.632430*R2);
		v += 0.056486*exp(-0.079053*R2);
		v *= R.x;
		return v;

		case 4: //valence Y function 
		v = 0.036590*exp(-2.324918*R2);
		v += 0.113359*exp(-0.632430*R2);
		v += 0.056486*exp(-0.079053*R2);
		v *= R.y;
		return v;

		case 5: //valence Z function 
		v = 0.036590*exp(-2.324918*R2);
		v += 0.113359*exp(-0.632430*R2);
		v += 0.056486*exp(-0.079053*R2);
		v *= R.z;
		return v;

		case 6: //extravalence S function 
		v = 0.058856*exp(-0.035962*R2);
		return v;

		case 7: //extravalence X function 
		v = 0.022323*exp(-0.035962*R2);
		v *= R.x;
		return v;

		case 8: //extravalence Y function 
		v = 0.022323*exp(-0.035962*R2);
		v *= R.y;
		return v;

		case 9: //extravalence Z function 
		v = 0.022323*exp(-0.035962*R2);
		v *= R.z;
		return v;

		case 10: //XX function 
		v = 0.098449*exp(-0.2000000*R2);
		v *= R.x*R.x;
		return v;
		
		case 11: //YY function 
		v = 0.098449*exp(-0.2000000*R2);
		v *= R.y*R.y;
		return v;

		case 12: //ZZ function 
		v = 0.098449*exp(-0.2000000*R2);
		v *= R.z*R.z;
		return v;

		case 13: //XY function 
		v = 0.098449*exp(-0.2000000*R2);
		v *= R.x*R.y;
		return v;

		case 14: //XZ function 
		v = 0.098449*exp(-0.2000000*R2);
		v *= R.x*R.z;
		return v;

		case 15: //YZ function 
		v = 0.098449*exp(-0.2000000*R2);
		v *= R.y*R.z;
		return v;
		}

	case 4: //Beryllium 
	switch((A).index)
	{
	    case 1: //core S function 
		v=0.293925*exp(-1264.585690*R2);
		v+=0.540949*exp(-189.936806*R2);
		v+=0.865152*exp(-43.159089*R2);
		v+=1.096463*exp(-12.098663*R2);
		v+=0.911268*exp(-3.806323*R2);
		v+=0.304500*exp(-1.272890*R2);
		return v;

		case 2: //valence S function 
		v=-0.191928*exp(-3.196463*R2);
		v+=-0.131538*exp(-0.747813*R2);
		v+=0.271705*exp(-0.219966*R2);
		return v;

		case 3: //valence X function 
		v=0.341045*exp(-3.196463*R2);
		v+=0.259261*exp(-0.747813*R2);
		v+=0.170487*exp(-0.219966*R2);
		v*=R.x;
		return v;

		case 4: //valence Y function 
        v=0.341045*exp(-3.196463*R2);
		v+=0.259261*exp(-0.747813*R2);
		v+=0.170487*exp(-0.219966*R2);
		v*=R.y;
		return v;

		case 5: //valence Z function 
		v=0.341045*exp(-3.196463*R2);
		v+=0.259261*exp(-0.747813*R2);
		v+=0.170487*exp(-0.219966*R2);
		v*=R.z;
		return v;

		case 6://extravalence S function 
		v=0.109521*exp(-0.082310*R2);
		return v;

		case 7: //extravalence X function 
		v=0.062843*exp(-0.082310*R2);
		v*=R.x;
		return v;

        case 8: //extravalence Y function 
		v=0.062843*exp(-0.082310*R2);
		v*=R.y;
		return v;

		case 9: //extravalence Z function 
		v=0.062843*exp(-0.082310*R2);
		v*=R.z;
		return v;

		case 10: //XX function 
		v=0.331142*exp(-0.400000*R2);
		v*=R.x*R.x;
		return v;

        case 11: //YY function 
		v=0.331142*exp(-0.400000*R2);
		v*=R.y*R.y;
		return v;

		case 12: //ZZ function 
		v=0.331142*exp(-0.400000*R2);
		v*=R.z*R.z;
		return v;

		case 13: //XY function 
		v=0.331142*exp(-0.400000*R2);
		v*=R.x*R.y;
		return v;

		case 14: //XZ function 
		v=0.331142*exp(-0.400000*R2);
		v*=R.x*R.z;
		return v;

		case 15: //YZ function 
		v=0.331142*exp(-0.400000*R2);
		v*=R.y*R.z;
		return v;
	}


	case 5:     //Boron 
	switch((A).index)
	{
		case 1: //core S function 
		v = 0.408026*exp(-2068.3882250*R2);
		v += 0.751576*exp(-310.649570*R2);
		v += 1.208381*exp(-70.683033*R2);
		v += 1.559450*exp(-19.861080*R2);
		v += 1.323639*exp(-6.299305*R2);
		v += 0.456207*exp(-2.127027*R2);
		return v;

		case 2: //valence S function 
		v = -0.297970*exp(-4.727941*R2);
		v += -0.106227*exp(-1.190338*R2);
		v += 0.374105*exp(-0.359412*R2);
		return v;

		case 3: //valence X function 
		v = 0.741324*exp(-4.727941*R2);
		v += 0.545585*exp(-1.190338*R2);
		v += 0.294908*exp(-0.359412*R2);
		v *= R.x;
		return v;

		case 4: //valence Y function 
		v = 0.741324*exp(-4.727941*R2);
		v += 0.545585*exp(-1.190338*R2);
		v += 0.294908*exp(-0.359412*R2);
		v *= R.y;
		return v;

		case 5: //valence Z function 
	    v = 0.741324*exp(-4.727941*R2);
		v += 0.545585*exp(-1.190338*R2);
		v += 0.294908*exp(-0.359412*R2);
		v *= R.z;
		return v;

		case 6: //extravalence S function 
		v = 0.151399*exp(-0.126751*R2);
		return v;

		case 7: //extravalence X function 
		v = 0.107803*exp(-0.126751*R2);
		v *= R.x;
		return v;

		case 8: //extravalence Y function 
		v = 0.107803*exp(-0.126751*R2);
		v *= R.y;
		return v;

		case 9: //extravalence Z function 
		v = 0.107803*exp(-0.126751*R2);
		v *= R.z;
		return v;

		case 10: //XX function 
		v = 0.673247*exp(-0.600000*R2);
		v *= R.x*R.x;
		return v;
		
		case 11: //YY function 
		v = 0.673247*exp(-0.600000*R2);
		v *= R.y*R.y;
		return v;

		case 12: //ZZ function 
		v = 0.673247*exp(-0.600000*R2);
		v *= R.z*R.z;
		return v;

		case 13: //XY function 
		v = 0.673247*exp(-0.600000*R2);
		v *= R.x*R.y;
		return v;

		case 14: //XZ function 
		v = 0.673247*exp(-0.600000*R2);
		v *= R.x*R.z;
		return v;

		case 15: //YZ function 
		v = 0.673247*exp(-0.600000*R2);
		v *= R.y*R.z;
		return v;
	}

	case 6: //CARBON 
	switch((A).index)
		{
		case 1: //core S function 
		v = 0.536345*exp(-3047.524880*R2);
		v += 0.989452*exp(-457.369518*R2);
		v += 1.597283*exp(-103.948685*R2);
		v += 2.079187*exp(-29.210155*R2);
		v += 1.774174*exp(-9.286663*R2);
		v += 0.612580*exp(-3.163927*R2);
		return v;

		case 2: //valence S function 
		v = -0.399556*exp(-7.868272*R2);
		v += -0.184155*exp(-1.881289*R2);
		v += 0.516390*exp(-0.544249*R2);
		return v;

		case 3: //valence X function 
		v = 1.296082*exp(-7.868272*R2);
		v += 0.993754*exp(-1.881289*R2);
		v += 0.495953*exp(-0.544249*R2);
		v *= R.x;
		return v;

		case 4: //valence Y function 
		v = 1.296082*exp(-7.868272*R2);
		v += 0.993754*exp(-1.881289*R2);
		v += 0.495953*exp(-0.544249*R2);
		v *= R.y;
		return v;

		case 5: //valence Z function 
		v = 1.296082*exp(-7.868272*R2);
		v += 0.993754*exp(-1.881289*R2);
		v += 0.495953*exp(-0.544249*R2);
		v *= R.z;
		return v;

		case 6: //extravalence S function 
		v = 0.187618*exp(-0.168714*R2);
		return v;

		case 7: //extravalence X function 
		v = 0.154128*exp(-0.168714*R2);
		v *= R.x;
		return v;

		case 8: //extravalence Y function 
		v = 0.154128*exp(-0.168714*R2);
		v *= R.y;
		return v;

		case 9: //extravalence Z function 
		v = 0.154128*exp(-0.168714*R2);
		v *= R.z;
		return v;

		case 10: //XX function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.x*R.x;
		return v;
		
		case 11: //YY function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.y*R.y;
		return v;

		case 12: //ZZ function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.z*R.z;
		return v;

		case 13: //XY function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.x*R.y;
		return v;

		case 14: //XZ function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.x*R.z;
		return v;

		case 15: //YZ function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.y*R.z;
		return v;
		}

    case 7: //NITROGEN 
	switch((A).index)
		{
		case 1: //core S function 
		v = 0.678998*exp(-4173.511460*R2);
		v += 1.250431*exp(-627.457911*R2);
		v +=  2.020356*exp(-142.902093*R2);
		v +=  2.644212*exp(-40.234329*R2);
		v += 2.265005*exp(-12.820213*R2);
		v += 0.779188*exp(-4.390437*R2);
		return v;

		case 2: //valence S function 
		v = -0.515875*exp(-11.626362*R2);
		v += -0.255023*exp(-2.716280*R2);
		v += 0.672735*exp(-0.772218*R2);
		return v;

		case 3: //valence X function 
		v = 2.068052*exp(-11.626362*R2);
		v += 1.610011*exp(-2.716280*R2);
		v += 0.764490*exp(-0.772218*R2);
		v *= R.x;
		return v;

		case 4: //valence Y function 
		v = 2.068052*exp(-11.626362*R2);
		v += 1.610011*exp(-2.716280*R2);
		v += 0.764490*exp(-0.772218*R2);
		v *= R.y;
		return v;

		case 5: //valence Z function 
		v = 2.068052*exp(-11.626362*R2);
		v += 1.610011*exp(-2.716280*R2);
		v += 0.764490*exp(-0.772218*R2);
		v *= R.z;
		return v;

		case 6: //extravalence S function 
		v = 0.222695*exp(-0.212031*R2);
		return v;

		case 7: //extravalence X function 
		v = 0.205088*exp(-0.212031*R2);
		v *= R.x;
		return v;

		case 8: //extravalence Y function 
		v = 0.205088*exp(-0.212031*R2);
		v *= R.y;
		return v;

		case 9: //extravalence Z function 
		v = 0.205088*exp(-0.212031*R2);
		v *= R.z;
		return v;
		

		case 10: //XX function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.x*R.x;
		return v;
		
		case 11: //YY function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.y*R.y;
		return v;

		case 12: //ZZ function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.z*R.z;
		return v;

		case 13: //XY function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.x*R.y;
		return v;

		case 14: //XZ function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.x*R.z;
		return v;

		case 15: //YZ function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.y*R.z;
		return v;
		}

    case 8: //OXYGEN 
	switch((A).index)
		{
		case 1: //core S function 
		v = 0.831724*exp(-5484.671660*R2);
		v += 1.530816*exp(-825.234946*R2);
		v +=  2.477149*exp(-188.046958*R2);
		v +=  3.256281*exp(-52.964500*R2);
		v += 2.792893*exp(-16.897570*R2);
		v += 0.954938*exp(-5.799635*R2);
		return v;

		case 2: //valence S function 
		v = -0.617934*exp(-15.539616*R2);
		v += -0.275721*exp(-3.599934*R2);
		v += 0.814208*exp(-1.013762*R2);
		return v;

		case 3: //valence X function 
		v = 3.116944*exp(-15.539616*R2);
		v +=  2.401438*exp(-3.599934*R2);
		v += 1.054360*exp(-1.013762*R2);
		v *= R.x;
		return v;

		case 4: //valence Y function 
		v = 3.116944*exp(-15.539616*R2);
		v +=  2.401438*exp(-3.599934*R2);
		v += 1.054360*exp(-1.013762*R2);
		v *= R.y;
		return v;

		case 5: //valence Z function 
		v = 3.116944*exp(-15.539616*R2);
		v +=  2.401438*exp(-3.599934*R2);
		v += 1.054360*exp(-1.013762*R2);
		v *= R.z;
		return v;

		case 6: //extravalence S function 
		v = 0.266956*exp(-0.270006*R2);
		return v;

		case 7: //extravalence X function 
		v = 0.277432*exp(-0.270006*R2);
		v *= R.x;
		return v;

		case 8: //extravalence Y function 
		v = 0.277432*exp(-0.270006*R2);
		v *= R.y;
		return v;

		case 9: //extravalence Z function 
		v = 0.277432*exp(-0.270006*R2);
		v *= R.z;
		return v;
		

		case 10: //XX function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.x*R.x;
		return v;
		
		case 11: //YY function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.y*R.y;
		return v;

		case 12: //ZZ function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.z*R.z;
		return v;

		case 13: //XY function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.x*R.y;
		return v;

		case 14: //XZ function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.x*R.z;
		return v;

		case 15: //YZ function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.y*R.z;
		return v;
		}

    case 9: //FLUORINE 
	switch((A).index)
		{
		case 1: //core S function 
		v = 0.992643*exp(-7001.713090*R2);
		v += 1.831228*exp(-1051.366090*R2);
		v +=  2.966112*exp(-239.285690*R2);
		v +=  3.909261*exp(-67.397445*R2);
		v += 3.355897*exp(-21.519957*R2);
		v += 1.140707*exp(-7.403101*R2);
		return v;

		case 2: //valence S function 
		v = -0.754511*exp(-20.847953*R2);
		v += -0.338921*exp(-4.808308*R2);
		v += 1.004155*exp(-1.344070*R2);
		return v;

		case 3: //valence X function 
		v = 4.548378*exp(-20.847953*R2);
		v += 3.510720*exp(-4.808308*R2);
		v += 1.490346*exp(-1.344070*R2);
		v *= R.x;
		return v;

		case 4: //valence Y function 
		v = 4.548378*exp(-20.847953*R2);
		v += 3.510720*exp(-4.808308*R2);
		v += 1.490346*exp(-1.344070*R2);
		v *= R.y;
		return v;

		case 5: //valence Z function 
		v = 4.548378*exp(-20.847953*R2);
		v += 3.510720*exp(-4.808308*R2);
		v += 1.490346*exp(-1.344070*R2);
		v *= R.z;
		return v;

		case 6: //extravalence S function 
		v = 0.329959*exp(-0.358151*R2);
		return v;

		case 7: //extravalence X function 
		v = 0.394933*exp(-0.358151*R2);
		v *= R.x;
		return v;

		case 8: //extravalence Y function 
		v = 0.394933*exp(-0.358151*R2);
		v *= R.y;
		return v;

		case 9: //extravalence Z function 
		v = 0.394933*exp(-0.358151*R2);
		v *= R.z;
		return v;

                case 10: //XX function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.x*R.x;
		return v;
		
		case 11: //YY function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.y*R.y;
		return v;

		case 12: //ZZ function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.z*R.z;
		return v;

		case 13: //XY function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.x*R.y;
		return v;

		case 14: //XZ function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.x*R.z;
		return v;

		case 15: //YZ function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.y*R.z;
		return v;
		}

    case 10: //NEON 
	switch((A).index)
		{
		case 1: //core S function 
		v = 1.181086*exp(-8425.851530*R2);
		v +=  2.171892*exp(-1268.519400*R2);
		v +=  3.508009*exp(-289.621414*R2);
		v +=  4.604068*exp(-81.859004*R2);
		v += 3.909700*exp(-26.251508*R2);
		v += 1.300415*exp(-9.094721*R2);
		return v;

		case 2: //valence S function 
		v = -0.892489*exp(-26.532131*R2);
		v += -0.404428*exp(-6.101755*R2);
		v += 1.194685*exp(-1.696272*R2);
		return v;

		case 3: //valence X function 
		v =  6.172229*exp(-26.532131*R2);
		v += 4.777738*exp(-6.101755*R2);
		v += 1.986579*exp(-1.696272*R2);
		v *= R.x;
		return v;

		case 4: //valence Y function 
		v =  6.172229*exp(-26.532131*R2);
		v += 4.777738*exp(-6.101755*R2);
		v += 1.986579*exp(-1.696272*R2);
		v *= R.y;
		return v;

		case 5: //valence Z function 
		v =  6.172229*exp(-26.532131*R2);
		v += 4.777738*exp(-6.101755*R2);
		v += 1.986579*exp(-1.696272*R2);
		v *= R.z;
		return v;

		case 6: //extravalence S function 
		v = 0.388847*exp(-0.445819*R2);
		return v;

		case 7: //extravalence X function 
		v = 0.519264*exp(-0.445819*R2);
		v *= R.x;
		return v;

		case 8: //extravalence Y function 
		v = 0.519264*exp(-0.445819*R2);
		v *= R.y;
		return v;

		case 9: //extravalence Z function 
		v = 0.519264*exp(-0.445819*R2);
		v *= R.z;
		return v;

		case 10: //XX function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.x*R.x;
		return v;
		
		case 11: //YY function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.y*R.y;
		return v;

		case 12: //ZZ function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.z*R.z;
		return v;

		case 13: //XY function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.x*R.y;
		return v;

		case 14: //XZ function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.x*R.z;
		return v;

		case 15: //YZ function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.y*R.z;
		return v;
		}
		
  case 15: //P
    switch((A).index)
		{
		case 1: //core S function 
		v = 2.170359*exp(-19413.300000*R2);
		v += 4.010907*exp(-2909.420000*R2);
		v += 6.506317*exp(-661.364000*R2);
		v += 8.609470*exp(-185.759000*R2);
		v += 7.373069*exp(-59.194300*R2);
		v += 2.261991*exp(-20.031000*R2);
		return v;

		case 2: //subvalence S function 
		v = -0.156820*exp(-339.478000*R2);
		v += -0.693775*exp(-81.010100*R2);
		v += -0.953723*exp(-25.878000*R2);
		v += 0.372034*exp(-9.452210*R2);
		v += 1.160081*exp(-3.665660*R2);
		v += 0.383706*exp(-1.467460*R2);
		return v;

		case 3: //subvalence X function 
		v = 9.481104*exp(-339.478000*R2);
		v += 11.672425*exp(-81.010100*R2);
		v += 11.627075*exp(-25.878000*R2);
		v += 8.017143*exp(-9.452210*R2);
		v += 3.260096*exp(-3.665660*R2);
		v += 0.549278*exp(-1.467460*R2);
		v *= R.x;
		return v;

		case 4: //subvalence Y function 
		v = 9.481104*exp(-339.478000*R2);
		v += 11.672425*exp(-81.010100*R2);
		v += 11.627075*exp(-25.878000*R2);
		v += 8.017143*exp(-9.452210*R2);
		v += 3.260096*exp(-3.665660*R2);
		v += 0.549278*exp(-1.467460*R2);
		v *= R.y;
		return v;

		case 5: //subvalence Z function 
		v = 9.481104*exp(-339.478000*R2);
		v += 11.672425*exp(-81.010100*R2);
		v += 11.627075*exp(-25.878000*R2);
		v += 8.017143*exp(-9.452210*R2);
		v += 3.260096*exp(-3.665660*R2);
		v += 0.549278*exp(-1.467460*R2);
		v *= R.z;
		return v;

		case 6: //valence S function 
		v = -0.367034*exp(-2.156230*R2);
		v += 0.018851*exp(-0.748997*R2);
		v += 0.299120*exp(-0.283145*R2);
		return v;

		case 7: //valence X function 
		v = -0.066166*exp(-2.156230*R2);
		v += 0.272197*exp(-0.748997*R2);
		v += 0.231235*exp(-0.283145*R2);
		v *= R.x;
		return v;

		case 8: //valence Y function 
		v = -0.066166*exp(-2.156230*R2);
		v += 0.272197*exp(-0.748997*R2);
		v += 0.231235*exp(-0.283145*R2);
		v *= R.y;
		return v;

		case 9: //valence Z function 
		v = -0.066166*exp(-2.156230*R2);
		v += 0.272197*exp(-0.748997*R2);
		v += 0.231235*exp(-0.283145*R2);
		v *= R.z;
		return v;


		case 10: //extravalence S function 
		v = 0.126579*exp(-0.099832*R2);
		return v;

		case 11: //extravalence X function 
		v =0.079988*exp(-0.099832*R2);
		v *= R.x;
		return v;

		case 12: //extravalence Y function 
		v =0.079988*exp(-0.099832*R2);
		v *= R.y;
		return v;

		case 13: //extravalence Z function 
		v =0.079988*exp(-0.099832*R2);
		v *= R.z;
		return v;

		case 14: //XX function 
		v = 0.578155*exp(-0.550000*R2);
		v *= R.x*R.x;
		return v;
		
		case 15: //YY function 
		v = 0.578155*exp(-0.550000*R2);
		v *= R.y*R.y;
		return v;

		case 16: //ZZ function 
		v = 0.578155*exp(-0.550000*R2);
		v *= R.z*R.z;
		return v;

		case 17: //XY function 
		v = 0.578155*exp(-0.550000*R2);
		v *= R.x*R.y;
		return v;

		case 18: //XZ function 
		v = 0.578155*exp(-0.550000*R2);
		v *= R.x*R.z;
		return v;

		case 19: //YZ function 
		v = 0.578155*exp(-0.550000*R2);
		v *= R.y*R.z;
		return v;

		}


	case 16: //SULFUR 
	switch((A).index)
		{
		case 1: //core S function 
		v = 2.399732*exp(-21917.100000*R2);
		v += 4.417299*exp(-3301.490000*R2);
		v += 7.148435*exp(-754.146000*R2);
		v += 9.467111*exp(-212.711000*R2);
		v += 8.155775*exp(-67.989600*R2);
		v += 2.534816*exp(-23.051500*R2);
		return v;

		case 2: //subvalence S function 
		v = -0.158204*exp(-423.735000*R2);
		v += -0.718089*exp(-100.710000*R2);
		v += -1.090665*exp(-32.159900*R2);
		v += 0.254639*exp(-11.807900*R2);
		v += 1.332545*exp(-4.631100*R2);
		v += 0.518623*exp(-1.870250*R2);
		return v;

		case 3: //subvalence X function 
		v = 11.128639*exp(-423.735000*R2);
		v += 13.952582*exp(-100.710000*R2);
		v += 14.240794*exp(-32.159900*R2);
		v += 10.208827*exp(-11.807900*R2);
		v += 4.385313*exp(-4.631100*R2);
		v += 0.798226*exp(-1.870250*R2);
		v *= R.x;
		return v;

		case 4: //subvalence Y function 
		v = 11.128639*exp(-423.735000*R2);
		v += 13.952582*exp(-100.710000*R2);
		v += 14.240794*exp(-32.159900*R2);
		v += 10.208827*exp(-11.807900*R2);
		v += 4.385313*exp(-4.631100*R2);
		v += 0.798226*exp(-1.870250*R2);
		v *= R.y;
		return v;

		case 5: //subvalence Z function 
		v = 11.128639*exp(-423.735000*R2);
		v += 13.952582*exp(-100.710000*R2);
		v += 14.240794*exp(-32.159900*R2);
		v += 10.208827*exp(-11.807900*R2);
		v += 4.385313*exp(-4.631100*R2);
		v += 0.798226*exp(-1.870250*R2);
		v *= R.z;
		return v;

		case 6: //valence S function 
		v = -0.367034*exp(-2.615840*R2);
		v += 0.044907*exp(-0.922167*R2);
		v += 0.335582*exp(-0.341287*R2);
		return v;

		case 7: //valence X function 
		v = -0.367034*exp(-2.615840*R2);
		v += 0.044907*exp(-0.922167*R2);
		v += 0.335582*exp(-0.341287*R2);
		v *= R.x;
		return v;

		case 8: //valence Y function 
		v =  -0.068808*exp(-2.615840*R2);
		v += 0.399652*exp(-0.922167*R2);
		v += 0.280536*exp(-0.341287*R2);
		v *= R.y;
		return v;

		case 9: //valence Z function 
		v =  -0.068808*exp(-2.615840*R2);
		v += 0.399652*exp(-0.922167*R2);
		v += 0.280536*exp(-0.341287*R2);
		v *= R.z;
		return v;


		case 10: //extravalence S function 
		v = 0.142730*exp(-0.117167*R2);
		return v;

		case 11: //extravalence X function 
		v =0.097712*exp(-0.117167*R2);
		v *= R.x;
		return v;

		case 12: //extravalence Y function 
		v =0.097712*exp(-0.117167*R2);
		v *= R.y;
		return v;

		case 13: //extravalence Z function 
		v =0.097712*exp(-0.117167*R2);
		v *= R.z;
		return v;

		case 14: //XX function 
		v = 0.774476*exp(-0.650000*R2);
		v *= R.x*R.x;
		return v;
		
		case 15: //YY function 
		v = 0.774476*exp(-0.650000*R2);
		v *= R.y*R.y;
		return v;

		case 16: //ZZ function 
		v = 0.774476*exp(-0.650000*R2);
		v *= R.z*R.z;
		return v;

		case 17: //XY function 
		v = 0.774476*exp(-0.650000*R2);
		v *= R.x*R.y;
		return v;

		case 18: //XZ function 
		v = 0.774476*exp(-0.650000*R2);
		v *= R.x*R.z;
		return v;

		case 19: //YZ function 
		v = 0.774476*exp(-0.650000*R2);
		v *= R.y*R.z;
		return v;

		}

	case 17: //CHLORINE 
	switch((A).index)
		{
		case 1: //core S function 
		v = 2.611296*exp(-25180.100000*R2);
		v += 4.822217*exp(-3780.350000*R2);
		v += 7.823932*exp(-860.474000*R2);
		v += 10.388253*exp(-242.145000*R2);
		v += 8.977789*exp(-77.334900*R2);
		v += 2.808761*exp(-26.247000*R2);
		return v;

		case 2: //subvalence S function 
		v = -0.170987*exp(-491.765000*R2);
		v += -0.778641*exp(-116.984000*R2);
		v += -1.213271*exp(-37.415300*R2);
		v += 0.229508*exp(-13.783400*R2);
		v += 1.498690*exp(-5.452150*R2);
		v += 0.604202*exp(-2.225880*R2);
		return v;

		case 3: //subvalence X function 
		v = 13.168757*exp(-491.765000*R2);
		v += 16.626258*exp(-116.984000*R2);
		v += 17.131445*exp(-37.415300*R2);
		v += 12.414939*exp(-13.783400*R2);
		v += 5.385835*exp(-5.452150*R2);
		v += 0.977199*exp(-2.225880*R2);
		v *= R.x;
		return v;

		case 4: //subvalence Y function 
		v = 13.168757*exp(-491.765000*R2);
		v += 16.626258*exp(-116.984000*R2);
		v += 17.131445*exp(-37.415300*R2);
		v += 12.414939*exp(-13.783400*R2);
		v += 5.385835*exp(-5.452150*R2);
		v += 0.977199*exp(-2.225880*R2);
		v *= R.y;
		return v;

		case 5: //subvalence Z function 
		v = 13.168757*exp(-491.765000*R2);
		v += 16.626258*exp(-116.984000*R2);
		v += 17.131445*exp(-37.415300*R2);
		v += 12.414939*exp(-13.783400*R2);
		v += 5.385835*exp(-5.452150*R2);
		v += 0.977199*exp(-2.225880*R2);
		v *= R.z;
		return v;

		case 6: //valence S function 
		v = -0.428060*exp(-3.186490*R2);
		v += 0.048564*exp(-1.144270*R2);
		v += 0.394476*exp(-0.420377*R2);
		return v;

		case 7: //valence S function 
		v = -0.086775*exp(-3.186490*R2);
		v += 0.545848*exp(-1.144270*R2);
		v += 0.358735*exp(-0.420377*R2);
		v *= R.x;
		return v;

		case 8: //valence S function 
		v = -0.086775*exp(-3.186490*R2);
		v += 0.545848*exp(-1.144270*R2);
		v += 0.358735*exp(-0.420377*R2);
		v *= R.y;
		return v;

		case 9: //valence S function 
		v = -0.086775*exp(-3.186490*R2);
		v += 0.545848*exp(-1.144270*R2);
		v += 0.358735*exp(-0.420377*R2);
		v *= R.z;
		return v;


		case 10: //extravalence S function 
		v = 0.165436*exp(-0.142657*R2);
		return v;

		case 11: //extravalence X function 
		v = 0.124970*exp(-0.142657*R2);
		v *= R.x;
		return v;

		case 12: //extravalence Y function 
		v = 0.124970*exp(-0.142657*R2);
		v *= R.y;
		return v;

		case 13: //extravalence Z function 
		v = 0.124970*exp(-0.142657*R2);
		v *= R.z;
		return v;
   
 		case 14: //XX function 
		v = 0.994871*exp(-0.750000*R2);
		v *= R.x*R.x;
		return v;
		
		case 15: //YY function 
		v = 0.994871*exp(-0.750000*R2);
		v *= R.y*R.y;
		return v;

		case 16: //ZZ function 
		v = 0.994871*exp(-0.750000*R2);
		v *= R.z*R.z;
		return v;

		case 17: //XY function 
		v = 0.994871*exp(-0.750000*R2);
		v *= R.x*R.y;
		return v;

		case 18: //XZ function 
		v = 0.994871*exp(-0.750000*R2);
		v *= R.x*R.z;
		return v;

		case 19: //YZ function 
		v = 0.994871*exp(-0.750000*R2);
		v *= R.y*R.z;
		return v;
		}

	case 18: //Ar 
	switch((A).index)
		{
		case 1: //core S function 
		v = 2.842040*exp(-28348.300000*R2);
		v += 5.247328*exp(-4257.620000*R2);
		v += 8.510279*exp(-969.857000*R2);
		v += 11.314439*exp(-273.263000*R2);
		v += 9.821320*exp(-87.369500*R2);
		v += 3.100361*exp(-29.686700*R2);
		return v;

		case 2: //subvalence S function 
		v = -0.180952*exp(-575.891000*R2);
		v += -0.829030*exp(-136.816000*R2);
		v += -1.345037*exp(-43.809800*R2);
		v += 0.159483*exp(-16.209400*R2);
		v += 1.668261*exp(-6.460840*R2);
		v += 0.723630*exp(-2.651140*R2);
		return v;

		case 3: //subvalence X function 
		v = 15.307645*exp(-575.891000*R2);
		v += 19.496086*exp(-136.816000*R2);
		v += 20.318020*exp(-43.809800*R2);
		v += 14.998107*exp(-16.209400*R2);
		v += 6.679030*exp(-6.460840*R2);
		v += 1.237480*exp(-2.651140*R2);
		v *= R.x;
		return v;

		case 4: //subvalence Y function 
		v = 15.307645*exp(-575.891000*R2);
		v += 19.496086*exp(-136.816000*R2);
		v += 20.318020*exp(-43.809800*R2);
		v += 14.998107*exp(-16.209400*R2);
		v += 6.679030*exp(-6.460840*R2);
		v += 1.237480*exp(-2.651140*R2);
		v *= R.y;
		return v;

		case 5: //subvalence Z function 
		v = 15.307645*exp(-575.891000*R2);
		v += 19.496086*exp(-136.816000*R2);
		v += 20.318020*exp(-43.809800*R2);
		v += 14.998107*exp(-16.209400*R2);
		v += 6.679030*exp(-6.460840*R2);
		v += 1.237480*exp(-2.651140*R2);
		v *= R.z;
		return v;

		case 6: //valence S function 
		v = -0.501676*exp(-3.860280*R2);
		v += 0.034934*exp(-1.413730*R2);
		v += 0.469305*exp(-0.516646*R2);
		return v;

		case 7: //valence X function 
		v = -0.122786*exp(-3.860280*R2);
		v += 0.713359*exp(-1.413730*R2);
		v += 0.464513*exp(-0.516646*R2);
		v *= R.x;
		return v;

		case 8: //valence Y function 
		v = -0.122786*exp(-3.860280*R2);
		v += 0.713359*exp(-1.413730*R2);
		v += 0.464513*exp(-0.516646*R2);
		v *= R.y;
		return v;

		case 9: //valence Z function 
		v = -0.122786*exp(-3.860280*R2);
		v += 0.713359*exp(-1.413730*R2);
		v += 0.464513*exp(-0.516646*R2);
		v *= R.z;
		return v;


		case 10: //extravalence S function 
		v = 0.191916*exp(-0.173888*R2);
		return v;

		case 11: //extravalence X function 
		v = 0.160058*exp(-0.173888*R2);
		v *= R.x;
		return v;

		case 12: //extravalence Y function 
		v = 0.160058*exp(-0.173888*R2);
		v *= R.y;
		return v;

		case 13: //extravalence Z function 
		v = 0.160058*exp(-0.173888*R2);
		v *= R.z;
		return v;
   
 		case 14: //XX function 
		v = 1.238490*exp(-0.850000*R2);
		v *= R.x*R.x;
		return v;
		
		case 15: //YY function 
		v = 1.238490*exp(-0.850000*R2);
		v *= R.y*R.y;
		return v;

		case 16: //ZZ function 
		v = 1.238490*exp(-0.850000*R2);
		v *= R.z*R.z;
		return v;

		case 17: //XY function 
		v = 1.238490*exp(-0.850000*R2);
		v *= R.x*R.y;
		return v;

		case 18: //XZ function 
		v = 1.238490*exp(-0.850000*R2);
		v *= R.x*R.z;
		return v;

		case 19: //YZ function 
		v = 1.238490*exp(-0.850000*R2);
		v *= R.y*R.z;
		return v;
		}
   
   case 24: //Cr 
	switch((A).index)
		{
		case 1: //core S function 
		v = 4.345911*exp(-51789.810000*R2);
		v += 8.029781*exp(-7776.849000*R2);
		v += 13.051735*exp(-1771.385000*R2);
		v += 17.484684*exp(-499.158800*R2);
		v += 15.383255*exp(-159.798200*R2);
		v += 4.983823*exp(-54.470210*R2);
		return v;

		case 2: //sub1valence S function 
		v = 0.318690*exp(-1064.328000*R2);
		v += 1.445377*exp(-253.213800*R2);
		v += 2.420617*exp(-81.609240*R2);
		v += -0.297886*exp(-30.481930*R2);
		v += -2.888260*exp(-12.294390*R2);
		v += -1.084661*exp(-5.037722*R2);
		return v;

		case 3: //sub1valence X function 
		v = 34.548592*exp(-1064.328000*R2);
		v += 44.700628*exp(-253.213800*R2);
		v += 47.218765*exp(-81.609240*R2);
		v += 35.210270*exp(-30.481930*R2);
		v += 15.188705*exp(-12.294390*R2);
		v += 2.270403*exp(-5.037722*R2);
		v *= R.x;
		return v;

		case 4: //sub1valence Y function 
		v = 34.548592*exp(-1064.328000*R2);
		v += 44.700628*exp(-253.213800*R2);
		v += 47.218765*exp(-81.609240*R2);
		v += 35.210270*exp(-30.481930*R2);
		v += 15.188705*exp(-12.294390*R2);
		v += 2.270403*exp(-5.037722*R2);
		v *= R.y;
		return v;

		case 5: //sub1valence Z function 
		v = 34.548592*exp(-1064.328000*R2);
		v += 44.700628*exp(-253.213800*R2);
		v += 47.218765*exp(-81.609240*R2);
		v += 35.210270*exp(-30.481930*R2);
		v += 15.188705*exp(-12.294390*R2);
		v += 2.270403*exp(-5.037722*R2);
		v *= R.z;
		return v;

     case 6: //sub2valence S function 
		v = -0.0402990*exp(-41.562910*R2);
		v += 0.365871*exp(-13.676270*R2);
		v += 0.681744*exp(-5.844390*R2);
		v += -0.412272*exp(-2.471609*R2);
		v += -0.537502*exp(-1.028308*R2);
    v += -0.070747*exp(-0.407250*R2);
		return v;

		case 7: //sub2valence X function 
		v = -1.011237*exp(-41.562910*R2);
		v += -1.052108*exp(-13.676270*R2);
		v += 0.753857*exp(-5.844390*R2);
		v += 1.730283*exp(-2.471609*R2);
		v += 0.745072*exp(-1.028308*R2);
    v += 0.083021*exp(-0.407250*R2);
		v *= R.x;
		return v;

		case 8: //sub2valence Y function 
		v = -1.011237*exp(-41.562910*R2);
		v += -1.052108*exp(-13.676270*R2);
		v += 0.753857*exp(-5.844390*R2);
		v += 1.730283*exp(-2.471609*R2);
		v += 0.745072*exp(-1.028308*R2);
    v += 0.083021*exp(-0.407250*R2);
		v *= R.y;
		return v;

		case 9: //sub2valence Z function 
		v = -1.011237*exp(-41.562910*R2);
		v += -1.052108*exp(-13.676270*R2);
		v += 0.753857*exp(-5.844390*R2);
		v += 1.730283*exp(-2.471609*R2);
		v += 0.745072*exp(-1.028308*R2);
    v += 0.083021*exp(-0.407250*R2);
		v *= R.z;
		return v;
   
		case 10: //valence S function 
		v = 0.058941*exp(-1.571464*R2);
		v += 0.145606*exp(-0.605580*R2);
		v += -0.143861*exp(-0.098561*R2);
		return v;

		case 11: //valence X function 
		v = -0.484061*exp(-1.571464*R2);
		v += 0.073144*exp(-0.605580*R2);
		v += 0.077282*exp(-0.098561*R2);
		v *= R.x;
		return v;

		case 12: //valence Y function 
		v = -0.484061*exp(-1.571464*R2);
		v += 0.073144*exp(-0.605580*R2);
		v += 0.077282*exp(-0.098561*R2);
		v *= R.y;
		return v;

		case 13: //valence Z function 
		v = -0.484061*exp(-1.571464*R2);
		v += 0.073144*exp(-0.605580*R2);
		v += 0.077282*exp(-0.098561*R2);
		v *= R.z;
		return v;

		case 14: //extravalence S function 
		v = 0.059465*exp(-0.036459*R2);
		return v;

		case 15: //extravalence X function 
		v = 0.022709*exp(-0.036459*R2);
		v *= R.x;
		return v;

		case 16: //extravalence Y function 
		v = 0.022709*exp(-0.036459*R2);
		v *= R.y;
		return v;

		case 17: //extravalence Z function 
		v = 0.022709*exp(-0.036459*R2);
		v *= R.z;
		return v;
   
 		case 18: //valence XX function 
		v = 23.318172*exp(-18.419300*R2);
    v += 9.849360*exp(-4.812661*R2);
    v += 2.227492*exp(-1.446447*R2);
		v *= R.x*R.x;
		return v;
		
		case 19: //valence YY function 
		v = 23.318172*exp(-18.419300*R2);
    v += 9.849360*exp(-4.812661*R2);
    v += 2.227492*exp(-1.446447*R2);
		v *= R.y*R.y;
		return v;

		case 20: //valence ZZ function 
		v = 23.318172*exp(-18.419300*R2);
    v += 9.849360*exp(-4.812661*R2);
    v += 2.227492*exp(-1.446447*R2);
		v *= R.z*R.z;
		return v;

		case 21: //valence XY function 
		v = 23.318172*exp(-18.419300*R2);
    v += 9.849360*exp(-4.812661*R2);
    v += 2.227492*exp(-1.446447*R2);
		v *= R.x*R.y;
		return v;

		case 22: //valence XZ function 
		v = 23.318172*exp(-18.419300*R2);
    v += 9.849360*exp(-4.812661*R2);
    v += 2.227492*exp(-1.446447*R2);
		v *= R.x*R.z;
		return v;

		case 23: //valence YZ function 
		v = 23.318172*exp(-18.419300*R2);
    v += 9.849360*exp(-4.812661*R2);
    v += 2.227492*exp(-1.446447*R2);
		v *= R.y*R.z;
		return v;
   
    case 24: //extravalence XX function 
		v = 0.331741*exp(-0.400413*R2);
		v *= R.x*R.x;
		return v;
		
		case 25: //extravalence YY function 
		v = 0.331741*exp(-0.400413*R2);
		v *= R.y*R.y;
		return v;

		case 26: //extravalence ZZ function 
		v = 0.331741*exp(-0.400413*R2);
		v *= R.z*R.z;
		return v;

		case 27: //extravalence XY function 
		v = 0.331741*exp(-0.400413*R2);
		v *= R.x*R.y;
		return v;

		case 28: //extravalence XZ function 
		v = 0.331741*exp(-0.400413*R2);
		v *= R.x*R.z;
		return v;

		case 29: //extravalence YZ function 
		v = 0.331741*exp(-0.400413*R2);
		v *= R.y*R.z;
		return v;
   
    case 30: // XXX function
    v = 0.891060*exp(-0.800000*R2);
    v *= R.x*R.x*R.x;
    return v;
    
    case 31: // YYY function
    v = 0.891060*exp(-0.800000*R2);
    v *= R.y*R.y*R.y;
    return v;
    
    case 32: // ZZZ function
    v = 0.891060*exp(-0.800000*R2);
    v *= R.z*R.z*R.z;
    return v;
    
    case 33: // XXY function
    v = 0.891060*exp(-0.800000*R2);
    v *= R.x*R.x*R.y;
    return v;
    
    case 34: // XXZ function
    v = 0.891060*exp(-0.800000*R2);
    v *= R.x*R.x*R.z;
    return v;
    
    case 35: // YYX function
    v = 0.891060*exp(-0.800000*R2);
    v *= R.y*R.y*R.x;
    return v;
    
    case 36: // YYZ function
    v = 0.891060*exp(-0.800000*R2);
    v *= R.y*R.y*R.z;
    return v;
    
    case 37: // ZZX function
    v = 0.891060*exp(-0.800000*R2);
    v *= R.z*R.z*R.x;
    return v;
    
    case 38: // ZZY function
    v = 0.891060*exp(-0.800000*R2);
    v *= R.z*R.z*R.y;
    return v;
    
    case 39: // XYZ function
    v = 0.891060*exp(-0.800000*R2);
    v *= R.x*R.y*R.z;
    return v;
		}
	cout<<"Basis does not exist"<<endl;
	getchar();
	break;
	}
return v;
}

double chi_31dddp(struct basis_function A,struct evector B)
{
	double v=0.0;
	struct evector R;
	double R2;
	R=vecsub(B,nucleus[(A).centre-1].r);
	R2=(R.x*R.x+R.y*R.y+R.z*R.z);

	switch((A).number)
	{
	case 1:
	switch((A).index)
		{
		case 1:
		v=0.214935*exp(-18.731137*R2);
		v+=0.364571*exp(-2.825394*R2);
		v+=0.415051*exp(-0.640122*R2);
		return v;

		case 2:
		v=0.181381*exp(-0.161278*R2);
		return v;
		
		case 3:
		v=0.058903*exp(-0.036000*R2);
		return v;

		case 4:
		v=1.605761*exp(-1.100000*R2);
		v *= R.x;
		return v;

		case 5:
		v=1.605761*exp(-1.100000*R2);
		v *= R.y;
		return v;

		case 6:
		v=1.605761*exp(-1.100000*R2);
		v *= R.z;
		return v;
		}


	case 6: //CARBON 
	switch((A).index)
		{
		case 1: //core S function 
		v = 0.536345*exp(-3047.524880*R2);
		v += 0.989452*exp(-457.369518*R2);
		v += 1.597283*exp(-103.948685*R2);
		v += 2.079187*exp(-29.210155*R2);
		v += 1.774174*exp(-9.286663*R2);
		v += 0.612580*exp(-3.163927*R2);
		return v;

		case 2: //valence S function 
		v = -0.399556*exp(-7.868272*R2);
		v += -0.184155*exp(-1.881289*R2);
		v += 0.516390*exp(-0.544249*R2);
		return v;

		case 3: //valence X function 
		v = 1.296082*exp(-7.868272*R2);
		v += 0.993754*exp(-1.881289*R2);
		v += 0.495953*exp(-0.544249*R2);
		v *= R.x;
		return v;

		case 4: //valence Y function 
		v = 1.296082*exp(-7.868272*R2);
		v += 0.993754*exp(-1.881289*R2);
		v += 0.495953*exp(-0.544249*R2);
		v *= R.y;
		return v;

		case 5: //valence Z function 
		v = 1.296082*exp(-7.868272*R2);
		v += 0.993754*exp(-1.881289*R2);
		v += 0.495953*exp(-0.544249*R2);
		v *= R.z;
		return v;

		case 6: //extravalence S function 
		v = 0.187618*exp(-0.168714*R2);
		return v;

		case 7: //extravalence X function 
		v = 0.154128*exp(-0.168714*R2);
		v *= R.x;
		return v;

		case 8: //extravalence Y function 
		v = 0.154128*exp(-0.168714*R2);
		v *= R.y;
		return v;

		case 9: //extravalence Z function 
		v = 0.154128*exp(-0.168714*R2);
		v *= R.z;
		return v;

		case 10: //extravalence S function 
		v = 0.068236*exp(-0.043800*R2);
		return v;

		case 11: //extravalence X function 
		v = 0.028562*exp(-0.043800*R2);
		v *= R.x;
		return v;

		case 12: //extravalence Y function 
		v = 0.028562*exp(-0.043800*R2);
		v *= R.y;
		return v;

		case 13: //extravalence Z function 
		v = 0.028562*exp(-0.043800*R2);
		v *= R.z;
		return v;

		case 14: //XX function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.x*R.x;
		return v;
		
		case 15: //YY function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.y*R.y;
		return v;

		case 16: //ZZ function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.z*R.z;
		return v;

		case 17: //XY function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.x*R.y;
		return v;

		case 18: //XZ function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.x*R.z;
		return v;

		case 19: //YZ function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.y*R.z;
		return v;
		}

    case 7: //NITROGEN 
	switch((A).index)
		{
		case 1: //core S function 
		v = 0.678998*exp(-4173.511460*R2);
		v += 1.250431*exp(-627.457911*R2);
		v +=  2.020356*exp(-142.902093*R2);
		v +=  2.644212*exp(-40.234329*R2);
		v += 2.265005*exp(-12.820213*R2);
		v += 0.779188*exp(-4.390437*R2);
		return v;

		case 2: //valence S function 
		v = -0.515875*exp(-11.626362*R2);
		v += -0.255023*exp(-2.716280*R2);
		v += 0.672735*exp(-0.772218*R2);
		return v;

		case 3: //valence X function 
		v = 2.068052*exp(-11.626362*R2);
		v += 1.610011*exp(-2.716280*R2);
		v += 0.764490*exp(-0.772218*R2);
		v *= R.x;
		return v;

		case 4: //valence Y function 
		v = 2.068052*exp(-11.626362*R2);
		v += 1.610011*exp(-2.716280*R2);
		v += 0.764490*exp(-0.772218*R2);
		v *= R.y;
		return v;

		case 5: //valence Z function 
		v = 2.068052*exp(-11.626362*R2);
		v += 1.610011*exp(-2.716280*R2);
		v += 0.764490*exp(-0.772218*R2);
		v *= R.z;
		return v;

		case 6: //extravalence S function 
		v = 0.222695*exp(-0.212031*R2);
		return v;

		case 7: //extravalence X function 
		v = 0.205088*exp(-0.212031*R2);
		v *= R.x;
		return v;

		case 8: //extravalence Y function 
		v = 0.205088*exp(-0.212031*R2);
		v *= R.y;
		return v;

		case 9: //extravalence Z function 
		v = 0.205088*exp(-0.212031*R2);
		v *= R.z;
		return v;

		case 10: //extravalence S function 
		v = 0.090581*exp(-0.063900*R2);
		return v;

		case 11: //extravalence X function 
		v = 0.045795*exp(-0.063900*R2);
		v *= R.x;
		return v;

		case 12: //extravalence Y function 
		v = 0.045795*exp(-0.063900*R2);
		v *= R.y;
		return v;

		case 13: //extravalence Z function 
		v = 0.045795*exp(-0.063900*R2);
		v *= R.z;
		return v;
		

		case 14: //XX function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.x*R.x;
		return v;
		
		case 15: //YY function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.y*R.y;
		return v;

		case 16: //ZZ function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.z*R.z;
		return v;

		case 17: //XY function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.x*R.y;
		return v;

		case 18: //XZ function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.x*R.z;
		return v;

		case 19: //YZ function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.y*R.z;
		return v;
		}

    case 8: //OXYGEN 
	switch((A).index)
		{
		case 1: //core S function 
		v = 0.831724*exp(-5484.671660*R2);
		v += 1.530816*exp(-825.234946*R2);
		v +=  2.477149*exp(-188.046958*R2);
		v +=  3.256281*exp(-52.964500*R2);
		v += 2.792893*exp(-16.897570*R2);
		v += 0.954938*exp(-5.799635*R2);
		return v;

		case 2: //valence S function 
		v = -0.617934*exp(-15.539616*R2);
		v += -0.275721*exp(-3.599934*R2);
		v += 0.814208*exp(-1.013762*R2);
		return v;

		case 3: //valence X function 
		v = 3.116944*exp(-15.539616*R2);
		v +=  2.401438*exp(-3.599934*R2);
		v += 1.054360*exp(-1.013762*R2);
		v *= R.x;
		return v;

		case 4: //valence Y function 
		v = 3.116944*exp(-15.539616*R2);
		v +=  2.401438*exp(-3.599934*R2);
		v += 1.054360*exp(-1.013762*R2);
		v *= R.y;
		return v;

		case 5: //valence Z function 
		v = 3.116944*exp(-15.539616*R2);
		v +=  2.401438*exp(-3.599934*R2);
		v += 1.054360*exp(-1.013762*R2);
		v *= R.z;
		return v;

		case 6: //extravalence S function 
		v = 0.266956*exp(-0.270006*R2);
		return v;

		case 7: //extravalence X function 
		v = 0.277432*exp(-0.270006*R2);
		v *= R.x;
		return v;

		case 8: //extravalence Y function 
		v = 0.277432*exp(-0.270006*R2);
		v *= R.y;
		return v;

		case 9: //extravalence Z function 
		v = 0.277432*exp(-0.270006*R2);
		v *= R.z;
		return v;

		case 10: //extravalence S function 
		v = 0.111700*exp(-0.084500*R2);
		return v;

		case 11: //extravalence X function 
		v = 0.064940*exp(-0.084500*R2);
		v *= R.x;
		return v;

		case 12: //extravalence Y function 
		v = 0.064940*exp(-0.084500*R2);
		v *= R.y;
		return v;

		case 13: //extravalence Z function 
		v = 0.064940*exp(-0.084500*R2);
		v *= R.z;
		return v;
		

		case 14: //XX function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.x*R.x;
		return v;
		
		case 15: //YY function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.y*R.y;
		return v;

		case 16: //ZZ function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.z*R.z;
		return v;

		case 17: //XY function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.x*R.y;
		return v;

		case 18: //XZ function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.x*R.z;
		return v;

		case 19: //YZ function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.y*R.z;
		return v;
		}
	cout<<"Basis does not exist"<<endl;
	getchar();
	break;
	}
return v;
}

double chi_31ddp(struct basis_function A,struct evector B)
{
	double v=0.0;
	struct evector R;
	double R2;
	R=vecsub(B,nucleus[(A).centre-1].r);
	R2=(R.x*R.x+R.y*R.y+R.z*R.z);

	switch((A).number)
	{
	case 1:
	switch((A).index)
		{
		case 1:
		v=0.214935*exp(-18.731137*R2);
		v+=0.364571*exp(-2.825394*R2);
		v+=0.415051*exp(-0.640122*R2);
		return v;

		case 2:
		v=0.181381*exp(-0.161278*R2);
		return v;

		case 4:
		v=1.605761*exp(-1.100000*R2);
		v *= R.x;
		return v;

		case 5:
		v=1.605761*exp(-1.100000*R2);
		v *= R.y;
		return v;

		case 6:
		v=1.605761*exp(-1.100000*R2);
		v *= R.z;
		return v;
		}


	case 6: //CARBON 
	switch((A).index)
		{
		case 1: //core S function 
		v = 0.536345*exp(-3047.524880*R2);
		v += 0.989452*exp(-457.369518*R2);
		v += 1.597283*exp(-103.948685*R2);
		v += 2.079187*exp(-29.210155*R2);
		v += 1.774174*exp(-9.286663*R2);
		v += 0.612580*exp(-3.163927*R2);
		return v;

		case 2: //valence S function 
		v = -0.399556*exp(-7.868272*R2);
		v += -0.184155*exp(-1.881289*R2);
		v += 0.516390*exp(-0.544249*R2);
		return v;

		case 3: //valence X function 
		v = 1.296082*exp(-7.868272*R2);
		v += 0.993754*exp(-1.881289*R2);
		v += 0.495953*exp(-0.544249*R2);
		v *= R.x;
		return v;

		case 4: //valence Y function 
		v = 1.296082*exp(-7.868272*R2);
		v += 0.993754*exp(-1.881289*R2);
		v += 0.495953*exp(-0.544249*R2);
		v *= R.y;
		return v;

		case 5: //valence Z function 
		v = 1.296082*exp(-7.868272*R2);
		v += 0.993754*exp(-1.881289*R2);
		v += 0.495953*exp(-0.544249*R2);
		v *= R.z;
		return v;

		case 6: //extravalence S function 
		v = 0.187618*exp(-0.168714*R2);
		return v;

		case 7: //extravalence X function 
		v = 0.154128*exp(-0.168714*R2);
		v *= R.x;
		return v;

		case 8: //extravalence Y function 
		v = 0.154128*exp(-0.168714*R2);
		v *= R.y;
		return v;

		case 9: //extravalence Z function 
		v = 0.154128*exp(-0.168714*R2);
		v *= R.z;
		return v;

		case 10: //extravalence S function 
		v = 0.068236*exp(-0.043800*R2);
		return v;

		case 11: //extravalence X function 
		v = 0.028562*exp(-0.043800*R2);
		v *= R.x;
		return v;

		case 12: //extravalence Y function 
		v = 0.028562*exp(-0.043800*R2);
		v *= R.y;
		return v;

		case 13: //extravalence Z function 
		v = 0.028562*exp(-0.043800*R2);
		v *= R.z;
		return v;

		case 14: //XX function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.x*R.x;
		return v;
		
		case 15: //YY function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.y*R.y;
		return v;

		case 16: //ZZ function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.z*R.z;
		return v;

		case 17: //XY function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.x*R.y;
		return v;

		case 18: //XZ function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.x*R.z;
		return v;

		case 19: //YZ function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.y*R.z;
		return v;
		}

    case 7: //NITROGEN 
	switch((A).index)
		{
		case 1: //core S function 
		v = 0.678998*exp(-4173.511460*R2);
		v += 1.250431*exp(-627.457911*R2);
		v +=  2.020356*exp(-142.902093*R2);
		v +=  2.644212*exp(-40.234329*R2);
		v += 2.265005*exp(-12.820213*R2);
		v += 0.779188*exp(-4.390437*R2);
		return v;

		case 2: //valence S function 
		v = -0.515875*exp(-11.626362*R2);
		v += -0.255023*exp(-2.716280*R2);
		v += 0.672735*exp(-0.772218*R2);
		return v;

		case 3: //valence X function 
		v = 2.068052*exp(-11.626362*R2);
		v += 1.610011*exp(-2.716280*R2);
		v += 0.764490*exp(-0.772218*R2);
		v *= R.x;
		return v;

		case 4: //valence Y function 
		v = 2.068052*exp(-11.626362*R2);
		v += 1.610011*exp(-2.716280*R2);
		v += 0.764490*exp(-0.772218*R2);
		v *= R.y;
		return v;

		case 5: //valence Z function 
		v = 2.068052*exp(-11.626362*R2);
		v += 1.610011*exp(-2.716280*R2);
		v += 0.764490*exp(-0.772218*R2);
		v *= R.z;
		return v;

		case 6: //extravalence S function 
		v = 0.222695*exp(-0.212031*R2);
		return v;

		case 7: //extravalence X function 
		v = 0.205088*exp(-0.212031*R2);
		v *= R.x;
		return v;

		case 8: //extravalence Y function 
		v = 0.205088*exp(-0.212031*R2);
		v *= R.y;
		return v;

		case 9: //extravalence Z function 
		v = 0.205088*exp(-0.212031*R2);
		v *= R.z;
		return v;

		case 10: //extravalence S function 
		v = 0.090581*exp(-0.063900*R2);
		return v;

		case 11: //extravalence X function 
		v = 0.045795*exp(-0.063900*R2);
		v *= R.x;
		return v;

		case 12: //extravalence Y function 
		v = 0.045795*exp(-0.063900*R2);
		v *= R.y;
		return v;

		case 13: //extravalence Z function 
		v = 0.045795*exp(-0.063900*R2);
		v *= R.z;
		return v;
		

		case 14: //XX function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.x*R.x;
		return v;
		
		case 15: //YY function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.y*R.y;
		return v;

		case 16: //ZZ function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.z*R.z;
		return v;

		case 17: //XY function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.x*R.y;
		return v;

		case 18: //XZ function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.x*R.z;
		return v;

		case 19: //YZ function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.y*R.z;
		return v;
		}

    case 8: //OXYGEN 
	switch((A).index)
		{
		case 1: //core S function 
		v = 0.831724*exp(-5484.671660*R2);
		v += 1.530816*exp(-825.234946*R2);
		v +=  2.477149*exp(-188.046958*R2);
		v +=  3.256281*exp(-52.964500*R2);
		v += 2.792893*exp(-16.897570*R2);
		v += 0.954938*exp(-5.799635*R2);
		return v;

		case 2: //valence S function 
		v = -0.617934*exp(-15.539616*R2);
		v += -0.275721*exp(-3.599934*R2);
		v += 0.814208*exp(-1.013762*R2);
		return v;

		case 3: //valence X function 
		v = 3.116944*exp(-15.539616*R2);
		v +=  2.401438*exp(-3.599934*R2);
		v += 1.054360*exp(-1.013762*R2);
		v *= R.x;
		return v;

		case 4: //valence Y function 
		v = 3.116944*exp(-15.539616*R2);
		v +=  2.401438*exp(-3.599934*R2);
		v += 1.054360*exp(-1.013762*R2);
		v *= R.y;
		return v;

		case 5: //valence Z function 
		v = 3.116944*exp(-15.539616*R2);
		v +=  2.401438*exp(-3.599934*R2);
		v += 1.054360*exp(-1.013762*R2);
		v *= R.z;
		return v;

		case 6: //extravalence S function 
		v = 0.266956*exp(-0.270006*R2);
		return v;

		case 7: //extravalence X function 
		v = 0.277432*exp(-0.270006*R2);
		v *= R.x;
		return v;

		case 8: //extravalence Y function 
		v = 0.277432*exp(-0.270006*R2);
		v *= R.y;
		return v;

		case 9: //extravalence Z function 
		v = 0.277432*exp(-0.270006*R2);
		v *= R.z;
		return v;

		case 10: //extravalence S function 
		v = 0.111700*exp(-0.084500*R2);
		return v;

		case 11: //extravalence X function 
		v = 0.064940*exp(-0.084500*R2);
		v *= R.x;
		return v;

		case 12: //extravalence Y function 
		v = 0.064940*exp(-0.084500*R2);
		v *= R.y;
		return v;

		case 13: //extravalence Z function 
		v = 0.064940*exp(-0.084500*R2);
		v *= R.z;
		return v;
		

		case 14: //XX function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.x*R.x;
		return v;
		
		case 15: //YY function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.y*R.y;
		return v;

		case 16: //ZZ function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.z*R.z;
		return v;

		case 17: //XY function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.x*R.y;
		return v;

		case 18: //XZ function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.x*R.z;
		return v;

		case 19: //YZ function 
		v = 1.113825*exp(-0.800000*R2);
		v *= R.y*R.z;
		return v;
		}
	cout<<"Basis does not exist"<<endl;
	getchar();
	break;
	}
return v;
}

double chi_311d(struct basis_function A,struct evector B)
{
	double v=0.0;
	struct evector R;
	double R2;
	R=vecsub(B,nucleus[(A).centre-1].r);
	R2=(R.x*R.x+R.y*R.y+R.z*R.z);

	switch((A).number)
	{
	case 1:
	switch((A).index)
		{
		case 1:
		v=0.255069*exp(-33.865000*R2);
		v+=0.460109*exp(-5.094790*R2);
		v+=0.678321*exp(-1.158790*R2);
		return v;

		case 2:
		v=0.307371*exp(-0.325840*R2);
		return v;
   
    case 3:
		v=0.129336*exp(-0.102741*R2);
		return v;
		}

	

	case 6: //CARBON 
	switch((A).index)
		{
		case 1: //core S function 
		v = 0.778202*exp(-4563.240000*R2);
		v += 1.448695*exp(-682.024000*R2);
		v += 2.383089*exp(-154.973000*R2);
		v += 3.200089*exp(-44.455300*R2);
		v += 3.013004*exp(-13.029000*R2);
		v += 0.247599*exp(-1.827730*R2);
		return v;

		case 2: //valence S function 
		v = 0.800629*exp(-20.964200*R2);
		v += 2.127420*exp(-4.803310*R2);
		v += -0.002868*exp(-1.459330*R2);
		return v;

		case 3: //valence X function 
		v = 2.573592*exp(-20.964200*R2);
		v += 2.408248*exp(-4.803310*R2);
		v += 1.865281*exp(-1.459330*R2);
		v *= R.x;
		return v;

		case 4: //valence Y function 
		v = 2.573592*exp(-20.964200*R2);
		v += 2.408248*exp(-4.803310*R2);
		v += 1.865281*exp(-1.459330*R2);
		v *= R.y;
		return v;

		case 5: //valence Z function 
		v = 2.573592*exp(-20.964200*R2);
		v += 2.408248*exp(-4.803310*R2);
		v += 1.865281*exp(-1.459330*R2);
		v *= R.z;
		return v;

		case 6: //extravalence S function 
		v = 0.413217*exp(-0.483456*R2);
		return v;

		case 7: //extravalence X function 
		v = 0.574627*exp(-0.483456*R2);
		v *= R.x;
		return v;

		case 8: //extravalence Y function 
		v = 0.574627*exp(-0.483456*R2);
		v *= R.y;
		return v;

		case 9: //extravalence Z function 
		v = 0.574627*exp(-0.483456*R2);
		v *= R.z;
		return v;

    case 10: //extravalence S function 
		v = 0.167976*exp(-0.145585*R2);
		return v;

		case 11: //extravalence X function 
		v = 0.128185*exp(-0.145585*R2);
		v *= R.x;
		return v;

		case 12: //extravalence Y function 
		v = 0.128185*exp(-0.145585*R2);
		v *= R.y;
		return v;

		case 13: //extravalence Z function 
		v = 0.128185*exp(-0.145585*R2);
		v *= R.z;
		return v;

		case 14: //extravalence S function 
		v = 0.068236*exp(-0.043800*R2);
		return v;

		case 15: //extravalence X function 
		v = 0.028562*exp(-0.043800*R2);
		v *= R.x;
		return v;

		case 16: //extravalence Y function 
		v = 0.028562*exp(-0.043800*R2);
		v *= R.y;
		return v;

		case 17: //extravalence Z function 
		v = 0.028562*exp(-0.043800*R2);
		v *= R.z;
		return v;
   
		case 18: //XX function 
		v = 0.725128*exp(-0.626000*R2);
		v *= R.x*R.x;
		return v;
		
		case 19: //YY function 
		v = 0.725128*exp(-0.626000*R2);
		v *= R.y*R.y;
		return v;

		case 20: //ZZ function 
		v = 0.725128*exp(-0.626000*R2);
		v *= R.z*R.z;
		return v;

		case 21: //XY function 
		v = 0.725128*exp(-0.626000*R2);
		v *= R.x*R.y;
		return v;

		case 22: //XZ function 
		v = 0.725128*exp(-0.626000*R2);
		v *= R.x*R.z;
		return v;

		case 23: //YZ function 
		v = 0.725128*exp(-0.626000*R2);
		v *= R.y*R.z;
		return v;
		}

    case 7: //NITROGEN 
	switch((A).index)
		{
		case 1: //core S function 
		v = 0.991968*exp(-6293.480000*R2);
		v += 1.823240*exp(-949.044000*R2);
		v += 2.979891*exp(-218.776000*R2);
		v += 4.000007*exp(-63.691600*R2);
		v += 3.881008*exp(-18.828200*R2);
		v += 0.386764*exp(-2.720230*R2);
		return v;

		case 2: //valence S function 
		v = 1.038501*exp(-30.633100*R2);
		v += 2.834794*exp(-7.026140*R2);
		v += -0.003208*exp(-2.112050*R2);
		return v;

		case 3: //valence X function 
		v = 3.935616*exp(-30.633100*R2);
		v += 3.870994*exp(-7.026140*R2);
		v += 2.967271*exp(-2.112050*R2);
		v *= R.x;
		return v;

		case 4: //valence Y function 
		v = 3.935616*exp(-30.633100*R2);
		v += 3.870994*exp(-7.026140*R2);
		v += 2.967271*exp(-2.112050*R2);
		v *= R.y;
		return v;

		case 5: //valence Z function 
		v = 3.935616*exp(-30.633100*R2);
		v += 3.870994*exp(-7.026140*R2);
		v += 2.967271*exp(-2.112050*R2);
		v *= R.z;
		return v;

		case 6: //extravalence S function 
		v = 0.536051*exp(-0.684009*R2);
		return v;

		case 7: //extravalence X function 
		v = 0.886681*exp(-0.684009*R2);
		v *= R.x;
		return v;

		case 8: //extravalence Y function 
		v = 0.886681*exp(-0.684009*R2);
		v *= R.y;
		return v;

		case 9: //extravalence Z function 
		v = 0.886681*exp(-0.684009*R2);
		v *= R.z;
		return v;

        case 10: //extravalence S function 
		v = 0.213850*exp(-0.200878*R2);
		return v;

		case 11: //extravalence X function 
		v = 0.191693*exp(-0.200878*R2);
		v *= R.x;
		return v;

		case 12: //extravalence Y function 
		v = 0.191693*exp(-0.200878*R2);
		v *= R.y;
		return v;

		case 13: //extravalence Z function 
		v = 0.191693*exp(-0.200878*R2);
		v *= R.z;
		return v;
   
		case 14: //extravalence S function 
		v = 0.090581*exp(-0.063900*R2);
		return v;

		case 15: //extravalence X function 
		v = 0.045795*exp(-0.063900*R2);
		v *= R.x;
		return v;

		case 16: //extravalence Y function 
		v = 0.045795*exp(-0.063900*R2);
		v *= R.y;
		return v;

		case 17: //extravalence Z function 
		v = 0.045795*exp(-0.063900*R2);
		v *= R.z;
		return v;

		case 18: //XX function 
		v = 1.403568*exp(-0.913000*R2);
		v *= R.x*R.x;
		return v;
		
		case 19: //YY function 
		v = 1.403568*exp(-0.913000*R2);
		v *= R.y*R.y;
		return v;

		case 20: //ZZ function 
		v = 1.403568*exp(-0.913000*R2);
		v *= R.z*R.z;
		return v;

		case 21: //XY function 
		v = 1.403568*exp(-0.913000*R2);
		v *= R.x*R.y;
		return v;

		case 22: //XZ function 
		v = 1.403568*exp(-0.913000*R2);
		v *= R.x*R.z;
		return v;

		case 23: //YZ function 
		v = 1.403568*exp(-0.913000*R2);
		v *= R.y*R.z;
		return v;
		}
   
   
    case 8: //OXYGEN 
	switch((A).index)
		{
		case 1: //core S function 
		v = 1.205013*exp(-8588.500000*R2);
		v += 2.216205*exp(-1297.230000*R2);
		v += 3.627452*exp(-299.296000*R2);
		v += 4.888452*exp(-87.377100*R2);
		v += 4.835721*exp(-25.678900*R2);
		v += 0.538229*exp(-3.740040*R2);
		return v;

		case 2: //valence S function 
		v = 1.341958*exp(-42.117500*R2);
		v += 3.587114*exp(-9.628370*R2);
		v += -0.005123*exp(-2.853320*R2);
		return v;

		case 3: //valence X function 
		v = 5.584018*exp(-42.117500*R2);
		v += 5.733366*exp(-9.628370*R2);
		v += 4.332955*exp(-2.853320*R2);
		v *= R.x;
		return v;

		case 4: //valence Y function 
		v = 5.584018*exp(-42.117500*R2);
		v += 5.733366*exp(-9.628370*R2);
		v += 4.332955*exp(-2.853320*R2);
		v *= R.y;
		return v;

		case 5: //valence Z function 
		v = 5.584018*exp(-42.117500*R2);
		v += 5.733366*exp(-9.628370*R2);
		v += 4.332955*exp(-2.853320*R2);
		v *= R.z;
		return v;

		case 6: //extravalence S function 
		v = 0.661659*exp(-0.905661*R2);
		return v;

		case 7: //extravalence X function 
		v = 1.259352*exp(-0.905661*R2);
		v *= R.x;
		return v;

		case 8: //extravalence Y function 
		v = 1.259352*exp(-0.905661*R2);
		v *= R.y;
		return v;

		case 9: //extravalence Z function 
		v = 1.259352*exp(-0.905661*R2);
		v *= R.z;
		return v;

        case 10: //extravalence S function 
		v = 0.256209*exp(-0.255611*R2);
		return v;

		case 11: //extravalence X function 
		v = 0.259068*exp(-0.255611*R2);
		v *= R.x;
		return v;

		case 12: //extravalence Y function 
		v = 0.259068*exp(-0.255611*R2);
		v *= R.y;
		return v;

		case 13: //extravalence Z function 
		v = 0.259068*exp(-0.255611*R2);
		v *= R.z;
		return v;
   
		case 14: //extravalence S function 
		v = 0.111700*exp(-0.084500*R2);
		return v;

		case 15: //extravalence X function 
		v = 0.064940*exp(-0.084500*R2);
		v *= R.x;
		return v;

		case 16: //extravalence Y function 
		v = 0.064940*exp(-0.084500*R2);
		v *= R.y;
		return v;

		case 17: //extravalence Z function 
		v = 0.064940*exp(-0.084500*R2);
		v *= R.z;
		return v;

		case 18: //XX function 
		v = 2.577026*exp(-1.292000*R2);
		v *= R.x*R.x;
		return v;
		
		case 19: //YY function 
		v = 2.577026*exp(-1.292000*R2);
		v *= R.y*R.y;
		return v;

		case 20: //ZZ function 
	  v = 2.577026*exp(-1.292000*R2);
		v *= R.z*R.z;
		return v;

		case 21: //XY function 
		v = 2.577026*exp(-1.292000*R2);
		v *= R.x*R.y;
		return v;

		case 22: //XZ function 
		v = 2.577026*exp(-1.292000*R2);
		v *= R.x*R.z;
		return v;

		case 23: //YZ function 
		v = 2.577026*exp(-1.292000*R2);
		v *= R.y*R.z;
		return v;
		}

		case 9: //FLOURINE 
	    switch((A).index)
		{
		case 1: //core S function 
		v = 1.418597*exp(-11427.100000*R2);
		v += 2.618472*exp(-1722.350000*R2);
		v += 4.308564*exp(-395.746000*R2);
		v += 5.845050*exp(-115.139000*R2);
		v += 5.859607*exp(-33.602600*R2);
		v += 0.705054*exp(-4.919010*R2);
		return v;

		case 2: //valence S function 
		v = 1.658608*exp(-55.444100*R2);
		v += 4.395937*exp(-12.632300*R2);
		v += -0.006446*exp(-3.717560*R2);
		return v;

		case 3: //valence X function 
		v = 7.647313*exp(-55.444100*R2);
		v += 8.060593*exp(-12.632300*R2);
		v += 6.036967*exp(-3.717560*R2);
		v *= R.x;
		return v;

		case 4: //valence Y function 
		v = 7.647313*exp(-55.444100*R2);
		v += 8.060593*exp(-12.632300*R2);
		v += 6.036967*exp(-3.717560*R2);
		v *= R.y;
		return v;

		case 5: //valence Z function 
		v = 7.647313*exp(-55.444100*R2);
		v += 8.060593*exp(-12.632300*R2);
		v += 6.036967*exp(-3.717560*R2);
		v *= R.z;
		return v;

		case 6: //extravalence S function 
		v = 0.799430*exp(-1.165450*R2);
		return v;

		case 7: //extravalence X function 
		v = 1.726065*exp(-1.165450*R2);
		v *= R.x;
		return v;

		case 8: //extravalence Y function 
		v = 1.726065*exp(-1.165450*R2);
		v *= R.y;
		return v;

		case 9: //extravalence Z function 
		v = 1.726065*exp(-1.165450*R2);
		v *= R.z;
		return v;

        case 10: //extravalence S function 
		v = 0.304574*exp(-0.321892*R2);
		return v;

		case 11: //extravalence X function 
		v = 0.345603*exp(-0.321892*R2);
		v *= R.x;
		return v;

		case 12: //extravalence Y function 
		v = 0.345603*exp(-0.321892*R2);
		v *= R.y;
		return v;

		case 13: //extravalence Z function 
		v = 0.345603*exp(-0.321892*R2);
		v *= R.z;
		return v;
   
		case 14: //extravalence S function 
		v = 0.133897*exp(-0.107600*R2);
		return v;

		case 15: //extravalence X function 
		v = 0.087843*exp(-0.107600*R2);
		v *= R.x;
		return v;

		case 16: //extravalence Y function 
		v = 0.087843*exp(-0.107600*R2);
		v *= R.y;
		return v;

		case 17: //extravalence Z function 
		v = 0.087843*exp(-0.107600*R2);
		v *= R.z;
		return v;

		case 18: //XX function 
		v = 4.382542*exp(-1.750000*R2);
		v *= R.x*R.x;
		return v;
		
		case 19: //YY function 
		v = 4.382542*exp(-1.750000*R2);
		v *= R.y*R.y;
		return v;

		case 20: //ZZ function 
	  v = 4.382542*exp(-1.750000*R2);
		v *= R.z*R.z;
		return v;

		case 21: //XY function 
		v = 4.382542*exp(-1.750000*R2);
		v *= R.x*R.y;
		return v;

		case 22: //XZ function 
		v = 4.382542*exp(-1.750000*R2);
		v *= R.x*R.z;
		return v;

		case 23: //YZ function 
		v = 4.382542*exp(-1.750000*R2);
		v *= R.y*R.z;
		return v;
		}

		case 17: //CHLORINE 
	    switch((A).index)
		{
		case 1: //core S function 
		v = 3.106856*exp(-105818.800000*R2);
		v += 5.798002*exp(-15872.000000*R2);
		v += 9.870066*exp(-3619.700000*R2);
		v += 15.300650*exp(-1030.800000*R2);
		v += 20.606283*exp(-339.910000*R2);
		v += 15.442868*exp(-124.538000*R2);
		return v;
		case 2: //subvalence S function 
		v = 3.654607*exp(-124.538000*R2);
		v += 8.286308*exp(-49.514000*R2);
		v += 2.014483*exp(-20.806000*R2);
		return v;
		case 3: //valence S function 
		v = 2.889525*exp(-6.464800*R2);
		return v;
		case 4: //valence S function 
		v = 1.427768*exp(-2.525400*R2);
		return v;
		case 5: //valence S function 
		v = 0.447585*exp(-0.537800*R2);
		return v;
		case 6: //valence S function 
		v = 0.207932*exp(-0.193500*R2);
		return v;

		case 7: //subvalence X function 
		v = 11.434355*exp(-589.780000*R2);
		v += 14.763290*exp(-139.850000*R2);
		v += 15.844116*exp(-44.795000*R2);
		v += 12.539798*exp(-16.612000*R2);
		v += 10.958480*exp(-6.599500*R2);
		v *= R.x;
		return v;
		case 8: //subvalence Y function 
		v = 11.434355*exp(-589.780000*R2);
		v += 14.763290*exp(-139.850000*R2);
		v += 15.844116*exp(-44.795000*R2);
		v += 12.539798*exp(-16.612000*R2);
		v += 10.958480*exp(-6.599500*R2);
		v *= R.y;
		return v;
		case 9: //subvalence Z function 
		v = 11.434355*exp(-589.780000*R2);
		v += 14.763290*exp(-139.850000*R2);
		v += 15.844116*exp(-44.795000*R2);
		v += 12.539798*exp(-16.612000*R2);
		v += 10.958480*exp(-6.599500*R2);
		v *= R.z;
		return v;
		case 10: //valence X function 
		v = -23.591093*exp(-6.599500*R2);
		v += 7.429171*exp(-2.714100*R2);
		v *= R.x;
		return v;
		case 11: //valence Y function 
		v = -23.591093*exp(-6.599500*R2);
		v += 7.429171*exp(-2.714100*R2);
		v *= R.y;
		return v;
		case 12: //valence Z function 
		v = -23.591093*exp(-6.599500*R2);
		v += 7.429171*exp(-2.714100*R2);
		v *= R.z;
		return v;
		case 13: //valence X function 
		v = 1.341814*exp(-0.952800*R2);
		v *= R.x;
		return v;
		case 14: //valence Y function 
		v = 1.341814*exp(-0.952800*R2);
		v *= R.y;
		return v;
		case 15: //valence Z function 
		v = 1.341814*exp(-0.952800*R2);
		v *= R.z;
		return v;
		case 16: //valence X function 
		v = 0.394724*exp(-0.358000*R2);
		v *= R.x;
		return v;
		case 17: //valence Y function 
		v = 0.394724*exp(-0.358000*R2);
		v *= R.y;
		return v;
		case 18: //valence Z function 
		v = 0.394724*exp(-0.358000*R2);
		v *= R.z;
		return v;
		case 19: //valence X function 
		v = 0.105944*exp(-0.125000*R2);
		v *= R.x;
		return v;
		case 20: //valence Y function 
		v = 0.105944*exp(-0.125000*R2);
		v *= R.y;
		return v;
		case 21: //valence Z function 
		v = 0.105944*exp(-0.125000*R2);
		v *= R.z;
		return v;
		case 22: //diffusion S function 
		v = 0.073429*exp(-0.048300*R2);
		v *= R.x;
		return v;
		case 23: //diffusion X function 
		v = 0.032276*exp(-0.048300*R2);
		v *= R.x;
		return v;
		case 24: //diffusion Y function 
		v = 0.032276*exp(-0.048300*R2);
		v *= R.y;
		return v;
		case 25: //diffusion Z function 
		v = 0.032276*exp(-0.048300*R2);
		v *= R.z;
		return v;
		
 		case 26: //XX function 
		v = 0.994871*exp(-0.750000*R2);
		v *= R.x*R.x;
		return v;
		case 27: //YY function 
		v = 0.994871*exp(-0.750000*R2);
		v *= R.y*R.y;
		return v;
		case 28: //ZZ function 
		v = 0.994871*exp(-0.750000*R2);
		v *= R.z*R.z;
		return v;
		case 29: //XY function 
		v = 0.994871*exp(-0.750000*R2);
		v *= R.x*R.y;
		return v;
		case 30: //XZ function 
		v = 0.994871*exp(-0.750000*R2);
		v *= R.x*R.z;
		return v;
		case 31: //YZ function 
		v = 0.994871*exp(-0.750000*R2);
		v *= R.y*R.z;
		return v;
		}

	cout<<"Basis does not exist"<<endl;
	getchar();
	break;
	}
return v;
}

double chi_311dddp(struct basis_function A,struct evector B)
{
	double v=0.0;
	struct evector R;
	double R2;
	R=vecsub(B,nucleus[(A).centre-1].r);
	R2=(R.x*R.x+R.y*R.y+R.z*R.z);

	switch((A).number)
	{
	case 1:
	switch((A).index)
		{
		case 1:
		v=0.255069*exp(-33.865000*R2);
		v+=0.460109*exp(-5.094790*R2);
		v+=0.678321*exp(-1.158790*R2);
		return v;

		case 2:
		v=0.307371*exp(-0.325840*R2);
		return v;
   
        case 3:
		v=0.129336*exp(-0.102741*R2);
		return v;

		case 4:
		v=0.058903*exp(-0.036000*R2);
		return v;

		case 5:
		v=0.994871*exp(-0.750000*R2);
		v *= R.x;
		return v;

		case 6:
		v=0.994871*exp(-0.750000*R2);
		v *= R.y;
		return v;

		case 7:
		v=0.994871*exp(-0.750000*R2);
		v *= R.z;
		return v;	
		}

	case 6: //CARBON 
	switch((A).index)
		{
		case 1: //core S function 
		v = 0.778202*exp(-4563.240000*R2);
		v += 1.448695*exp(-682.024000*R2);
		v += 2.383089*exp(-154.973000*R2);
		v += 3.200089*exp(-44.455300*R2);
		v += 3.013004*exp(-13.029000*R2);
		v += 0.247599*exp(-1.827730*R2);
		return v;

		case 2: //valence S function 
		v = 0.800629*exp(-20.964200*R2);
		v += 2.127420*exp(-4.803310*R2);
		v += -0.002868*exp(-1.459330*R2);
		return v;

		case 3: //valence X function 
		v = 2.573592*exp(-20.964200*R2);
		v += 2.408248*exp(-4.803310*R2);
		v += 1.865281*exp(-1.459330*R2);
		v *= R.x;
		return v;

		case 4: //valence Y function 
		v = 2.573592*exp(-20.964200*R2);
		v += 2.408248*exp(-4.803310*R2);
		v += 1.865281*exp(-1.459330*R2);
		v *= R.y;
		return v;

		case 5: //valence Z function 
		v = 2.573592*exp(-20.964200*R2);
		v += 2.408248*exp(-4.803310*R2);
		v += 1.865281*exp(-1.459330*R2);
		v *= R.z;
		return v;

		case 6: //extravalence S function 
		v = 0.413217*exp(-0.483456*R2);
		return v;

		case 7: //extravalence X function 
		v = 0.574627*exp(-0.483456*R2);
		v *= R.x;
		return v;

		case 8: //extravalence Y function 
		v = 0.574627*exp(-0.483456*R2);
		v *= R.y;
		return v;

		case 9: //extravalence Z function 
		v = 0.574627*exp(-0.483456*R2);
		v *= R.z;
		return v;

    case 10: //extravalence S function 
		v = 0.167976*exp(-0.145585*R2);
		return v;

		case 11: //extravalence X function 
		v = 0.128185*exp(-0.145585*R2);
		v *= R.x;
		return v;

		case 12: //extravalence Y function 
		v = 0.128185*exp(-0.145585*R2);
		v *= R.y;
		return v;

		case 13: //extravalence Z function 
		v = 0.128185*exp(-0.145585*R2);
		v *= R.z;
		return v;

		case 14: //extravalence S function 
		v = 0.068236*exp(-0.043800*R2);
		return v;

		case 15: //extravalence X function 
		v = 0.028562*exp(-0.043800*R2);
		v *= R.x;
		return v;

		case 16: //extravalence Y function 
		v = 0.028562*exp(-0.043800*R2);
		v *= R.y;
		return v;

		case 17: //extravalence Z function 
		v = 0.028562*exp(-0.043800*R2);
		v *= R.z;
		return v;
   
		case 18: //XX function 
		v = 0.725128*exp(-0.626000*R2);
		v *= R.x*R.x;
		return v;
		
		case 19: //YY function 
		v = 0.725128*exp(-0.626000*R2);
		v *= R.y*R.y;
		return v;

		case 20: //ZZ function 
		v = 0.725128*exp(-0.626000*R2);
		v *= R.z*R.z;
		return v;

		case 21: //XY function 
		v = 0.725128*exp(-0.626000*R2);
		v *= R.x*R.y;
		return v;

		case 22: //XZ function 
		v = 0.725128*exp(-0.626000*R2);
		v *= R.x*R.z;
		return v;

		case 23: //YZ function 
		v = 0.725128*exp(-0.626000*R2);
		v *= R.y*R.z;
		return v;
		}

    case 7: //NITROGEN 
	switch((A).index)
		{
		case 1: //core S function 
		v = 0.991968*exp(-6293.480000*R2);
		v += 1.823240*exp(-949.044000*R2);
		v += 2.979891*exp(-218.776000*R2);
		v += 4.000007*exp(-63.691600*R2);
		v += 3.881008*exp(-18.828200*R2);
		v += 0.386764*exp(-2.720230*R2);
		return v;

		case 2: //valence S function 
		v = 1.038501*exp(-30.633100*R2);
		v += 2.834794*exp(-7.026140*R2);
		v += -0.003208*exp(-2.112050*R2);
		return v;

		case 3: //valence X function 
		v = 3.935616*exp(-30.633100*R2);
		v += 3.870994*exp(-7.026140*R2);
		v += 2.967271*exp(-2.112050*R2);
		v *= R.x;
		return v;

		case 4: //valence Y function 
		v = 3.935616*exp(-30.633100*R2);
		v += 3.870994*exp(-7.026140*R2);
		v += 2.967271*exp(-2.112050*R2);
		v *= R.y;
		return v;

		case 5: //valence Z function 
		v = 3.935616*exp(-30.633100*R2);
		v += 3.870994*exp(-7.026140*R2);
		v += 2.967271*exp(-2.112050*R2);
		v *= R.z;
		return v;

		case 6: //extravalence S function 
		v = 0.536051*exp(-0.684009*R2);
		return v;

		case 7: //extravalence X function 
		v = 0.886681*exp(-0.684009*R2);
		v *= R.x;
		return v;

		case 8: //extravalence Y function 
		v = 0.886681*exp(-0.684009*R2);
		v *= R.y;
		return v;

		case 9: //extravalence Z function 
		v = 0.886681*exp(-0.684009*R2);
		v *= R.z;
		return v;

        case 10: //extravalence S function 
		v = 0.213850*exp(-0.200878*R2);
		return v;

		case 11: //extravalence X function 
		v = 0.191693*exp(-0.200878*R2);
		v *= R.x;
		return v;

		case 12: //extravalence Y function 
		v = 0.191693*exp(-0.200878*R2);
		v *= R.y;
		return v;

		case 13: //extravalence Z function 
		v = 0.191693*exp(-0.200878*R2);
		v *= R.z;
		return v;
   
		case 14: //extravalence S function 
		v = 0.090581*exp(-0.063900*R2);
		return v;

		case 15: //extravalence X function 
		v = 0.045795*exp(-0.063900*R2);
		v *= R.x;
		return v;

		case 16: //extravalence Y function 
		v = 0.045795*exp(-0.063900*R2);
		v *= R.y;
		return v;

		case 17: //extravalence Z function 
		v = 0.045795*exp(-0.063900*R2);
		v *= R.z;
		return v;

		case 18: //XX function 
		v = 1.403568*exp(-0.913000*R2);
		v *= R.x*R.x;
		return v;
		
		case 19: //YY function 
		v = 1.403568*exp(-0.913000*R2);
		v *= R.y*R.y;
		return v;

		case 20: //ZZ function 
		v = 1.403568*exp(-0.913000*R2);
		v *= R.z*R.z;
		return v;

		case 21: //XY function 
		v = 1.403568*exp(-0.913000*R2);
		v *= R.x*R.y;
		return v;

		case 22: //XZ function 
		v = 1.403568*exp(-0.913000*R2);
		v *= R.x*R.z;
		return v;

		case 23: //YZ function 
		v = 1.403568*exp(-0.913000*R2);
		v *= R.y*R.z;
		return v;
		}
   
   
    case 8: //OXYGEN 
	switch((A).index)
		{
		case 1: //core S function 
		v = 1.205013*exp(-8588.500000*R2);
		v += 2.216205*exp(-1297.230000*R2);
		v += 3.627452*exp(-299.296000*R2);
		v += 4.888452*exp(-87.377100*R2);
		v += 4.835721*exp(-25.678900*R2);
		v += 0.538229*exp(-3.740040*R2);
		return v;

		case 2: //valence S function 
		v = 1.341958*exp(-42.117500*R2);
		v += 3.587114*exp(-9.628370*R2);
		v += -0.005123*exp(-2.853320*R2);
		return v;

		case 3: //valence X function 
		v = 5.584018*exp(-42.117500*R2);
		v += 5.733366*exp(-9.628370*R2);
		v += 4.332955*exp(-2.853320*R2);
		v *= R.x;
		return v;

		case 4: //valence Y function 
		v = 5.584018*exp(-42.117500*R2);
		v += 5.733366*exp(-9.628370*R2);
		v += 4.332955*exp(-2.853320*R2);
		v *= R.y;
		return v;

		case 5: //valence Z function 
		v = 5.584018*exp(-42.117500*R2);
		v += 5.733366*exp(-9.628370*R2);
		v += 4.332955*exp(-2.853320*R2);
		v *= R.z;
		return v;

		case 6: //extravalence S function 
		v = 0.661659*exp(-0.905661*R2);
		return v;

		case 7: //extravalence X function 
		v = 1.259352*exp(-0.905661*R2);
		v *= R.x;
		return v;

		case 8: //extravalence Y function 
		v = 1.259352*exp(-0.905661*R2);
		v *= R.y;
		return v;

		case 9: //extravalence Z function 
		v = 1.259352*exp(-0.905661*R2);
		v *= R.z;
		return v;

        case 10: //extravalence S function 
		v = 0.256209*exp(-0.255611*R2);
		return v;

		case 11: //extravalence X function 
		v = 0.259068*exp(-0.255611*R2);
		v *= R.x;
		return v;

		case 12: //extravalence Y function 
		v = 0.259068*exp(-0.255611*R2);
		v *= R.y;
		return v;

		case 13: //extravalence Z function 
		v = 0.259068*exp(-0.255611*R2);
		v *= R.z;
		return v;
   
		case 14: //extravalence S function 
		v = 0.111700*exp(-0.084500*R2);
		return v;

		case 15: //extravalence X function 
		v = 0.064940*exp(-0.084500*R2);
		v *= R.x;
		return v;

		case 16: //extravalence Y function 
		v = 0.064940*exp(-0.084500*R2);
		v *= R.y;
		return v;

		case 17: //extravalence Z function 
		v = 0.064940*exp(-0.084500*R2);
		v *= R.z;
		return v;

		case 18: //XX function 
		v = 2.577026*exp(-1.292000*R2);
		v *= R.x*R.x;
		return v;
		
		case 19: //YY function 
		v = 2.577026*exp(-1.292000*R2);
		v *= R.y*R.y;
		return v;

		case 20: //ZZ function 
	  v = 2.577026*exp(-1.292000*R2);
		v *= R.z*R.z;
		return v;

		case 21: //XY function 
		v = 2.577026*exp(-1.292000*R2);
		v *= R.x*R.y;
		return v;

		case 22: //XZ function 
		v = 2.577026*exp(-1.292000*R2);
		v *= R.x*R.z;
		return v;

		case 23: //YZ function 
		v = 2.577026*exp(-1.292000*R2);
		v *= R.y*R.z;
		return v;
		}

	cout<<"Basis does not exist"<<endl;
	getchar();
	break;
	}
return v;
}
	

