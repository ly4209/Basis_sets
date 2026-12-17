#ifndef ssp_h
#define ssp_h

#include<iostream>
#include<fstream>
#include<string>
#include<cmath>
#include<cstdlib>
#include<iomanip>
#include<set>
#include<queue>
//#include"class.h"
#include"myheader.h"
using namespace std;

extern int M;
extern bool *exclude;
extern double **dismatrix;

/*bool findpath(bool oddOnly,double maxcost,Bag otherCycle,int *permutation,double &cost);
bool findPathsExcluding(Bag &bag,int *permutation,double &cost);

bool ssp(struct evector *home,struct evector *target,int start,int end,int *order,double &cost)
{
	int i,j,k;
	M=end-start;
	k=M;
	int *permutation;
	permutation=new int[end-start];
	for(i=0;i<k;i++) permutation[i]=i;
	dismatrix=new double*[k];
	for(i=0;i<k;i++) dismatrix[i]=new double[k];
	exclude=new bool[k];
	for(i=0;i<k;i++) exclude[i]=false;
	for(i=start;i<end;i++)
		for(j=start;j<end;j++)
			dismatrix[i-start][j-start]=pow(home[j].x-target[i].x,2)+pow(home[j].y-target[i].y,2)+pow(home[j].z-target[i].z,2);
	bool temp=findpath(false,0.0,NULL,permutation,cost);
	for(i=0;i<k;i++) order[i+start]=permutation[i]+start;
	for(i=0;i<k;i++) delete dismatrix[i];
	delete []dismatrix; dismatrix=NULL;
	delete []exclude; exclude=NULL;
	delete []permutation; permutation=NULL;
	return temp;
}

bool findpath(bool oddOnly,double maxcost,Bag otherCycle,int *permutation,double &cost)
{
	int i,j;
        double totalcost;
	set<Bag> oddCycles;
	for(i=0;i<M;i++)
	{
		if(exclude[i]) continue;
		ElecShortestPath sp;
		sp.findpathfrom(i);
		for(j=0;j<M;j++)
		{
			if(j!=i)
			{
				for(int jEven=1;jEven>=0;jEven--)
				{
					bool even=(jEven==1);
					if(sp.isLabelled(j,even))
					{
						totalcost=sp.getDist(j,even)+getCost(j,i);
						//cout<<sp.getDist(j)<<" "<<getCost(j,i)<<" "<<totalcost<<endl;
		            	if(totalcost<maxcost)
						{
					    	if(even&&!oddOnly)
							{ //cout<<"Found -ve cost even permutation. "<<totalcost<<endl; 
						      implementPath(sp,even,i,j,permutation);
                                                      cost=totalcost; 
						      return true;}
			            	if(!even&&oddOnly)
							{ //cout<<"Found complementary odd permutation. "<<totalcost<<endl; 
					          implementBag(otherCycle,permutation);
					          implementPath(sp,even,i,j,permutation);
					          cost=totalcost;
                                                  return true;}
		        	    	if(!oddOnly)
							{								
								Bag bag(totalcost);
			             		makebag(bag,sp,j,totalcost);				        
			        	     	oddCycles.insert(bag);			       
							}
						}
					}
				}
			}
		}
	}
	if(oddOnly) return false;
	//Bag ibag(0.0); Bag jbag(0.0);
	set<Bag>::iterator iter;
	for(iter=oddCycles.begin();iter!=oddCycles.end();++iter)
	{
		//cout<<"move to this"<<endl;
		Bag ibag=*iter;
		set<Bag>::iterator jter;
		for(jter=oddCycles.begin();jter!=oddCycles.end();++jter)
		{
			
			Bag jbag=*jter;
			if(ibag==jbag) { continue; }
			if(!ibag.overlaps(jbag))
			{
				implementBag(ibag,permutation);
				implementBag(jbag,permutation);
				cost=totalcost;
                                return true;
			}
			//jbag.erase();
		}
		//ibag.erase();
	}
	//ibag.erase(); jbag.erase();

	//Bag bag(0.0);
	while(!oddCycles.empty())
	{
		set<Bag>::iterator it;
		it=oddCycles.begin();
		//cout<<"move to this"<<endl;
		Bag bag(0.0);
		bag=*it;
		//cout<<"erase?"<<endl;
		oddCycles.erase(it++);
		//cout<<"erase done"<<endl;
		if(findPathsExcluding(bag,permutation,cost)) 
		{ //cout<<"Found -ve cost odd cycle + complementary odd path"<<endl; 
		  //bag.erase(); 
                  return true;}
	}
	//bag.erase();
	return false;
}

bool findPathsExcluding(Bag &bag,int *permutation,double &cost)
{
	excludeBag(bag);
	if(findpath(true,-bag.getCost(),bag,permutation,cost)) return true;
	unexcludeBag(bag);
	return false;
}*/
class Bag
{
private:
	double cost;
	int first;
	bool index[100];
	int next[100];
	//int flag; // Debug sign
public:
	Bag(double cost)
	{
		//flag=F; F++;
		//cout<<"construct bag "<<flag<<endl;
		(*this).cost=cost;
		//index=new bool[N];
		//bool index[5];
		for(int i=0;i<M;i++) index[i]=false;
	}
	Bag()
	{
		(*this).cost=cost;
		for(int i=0;i<M;i++) index[i]=false;
	}
	double getCost();
	bool contains(int index);
	void setContains(int index);
	int getFirst();
	void setFirst(int first);
	int getNext(int index);
	void setNext(int index,int next);
	bool overlaps(Bag &other);
	Bag& operator =(const Bag &other)
        { 
		this->cost=other.cost;
		this->first=other.first;
		//this->flag=other.flag;
		//this->index=new bool[N];
		for(int i=0;i<M;i++)
		{ this->index[i]=other.index[i];
		  this->next[i]=other.next[i];
		}
		return *this;
	}
	bool operator==(const Bag &other) const
	{
		for(int i=0;i<M;i++)
			if((*this).index[i]!=other.index[i]) return false;
		return true;
	}
	bool operator >(const Bag &other) const
	{
		if((*this).cost>other.cost) return 1;
		for(int i=0;i<M;i++)
			if((*this).index[i]&&!other.index[i]) return 1;
		return 0;
	}
	bool operator <(const Bag &other) const
	{
		if((*this).cost<other.cost) return true;
		for(int i=0;i<M;i++)
			if(!(*this).index[i]&&other.index[i]) return true;
		return false;
	}
};

class ElecShortestPath
{
    class Label
	{
	private:
		int index;
	    int prev;
		bool even;
		double dist;
	    int depth;
	    bool fixedLabel;

	public:
	    void inilabel(int index,bool even)
		{
			(*this).index=index;
			(*this).even=even;
			prev=-1;
			dist=999999.0;
			depth=0;
			fixedLabel=false;
		}
		//void inilabel(int index){(*this).index=index;}
		//void printlabel(){cout<<index<<" "<<prev<<" "<<dist<<" "<<depth<<" "<<fixedLabel<<endl;}
	    int getIndex(){return index;}
		bool isEven(){return even;}
	    double getDist(){return dist;}
	    int getDepth(){return depth;}
	    int getPrev(){return prev;}
	    bool hasFixedLabel(){return fixedLabel;}
	    void setLabel(bool even,double dist,int depth,int prev)
		{
			(*this).even=even;
			(*this).dist=dist;
			(*this).depth=depth;
			(*this).prev=prev;
			if(prev==-1) fixedLabel=false;
		}
	    void fixLabel(){fixedLabel=true;}
		int compare(Label L1,Label L2)
		{
		   int cmp1,cmp2;
		   if(L1.dist<L2.dist) cmp1=-1;
		   else if(L1.dist>L2.dist) cmp1=1;
		   else cmp1=0;
		   if(L1.index<L2.index) cmp2=-1;
		   else if(L1.index>L2.index) cmp2=1;
		   else cmp2=0;
		   if(cmp1!=0) return cmp1;
		   return cmp2;		
		}
		int compareTo(Label o){ return compare((*this), o);}
    
	    bool operator==(const Label &o) const
	    {
			if((*this).dist==o.dist&&(*this).index==o.index) return true;
			return false;
	    }
	    bool operator <(const Label &o) const
	    {
			if((*this).dist<o.dist) return true;
			if((*this).dist==o.dist)
				if((*this).index<o.index) return true;
			return false;
	    }
	};
    
    //The number of dest nodes 
	protected:
		int n;
		double cost;

    //The cost of travel between nodes 
        //CostFunc cost;

    //The labels on nodes - including prev node on path, and distance 
        //Label **labels;
		Label labels[100][2];

    //Create a shortest path builder object  
    public:
		ElecShortestPath ( )
		{
			//(*this).cost = cost;
			n = M;//cost.getNumNodes();
			//int b=2;
			//Label labels[100][2];
			//labels = new Label*[N];
			//for(int i=0;i<N;i++) labels[i]=new Label[b];
		}
	   int getPrev(int i,bool even) ;
       double getDist(int i,bool even) ;
       int getDepth(int i,bool even) ;
       bool isLabelled(int i,bool even) ;
	   bool inPath(int target,int leaf,bool leafEven);
	   bool isGoal(int nodeIndex,double dist,int depth);
       int findpathfrom(int source);
};
bool ssp(struct evector *home,struct evector *target,int start,int end,int *order,double maxcost);
bool findpath(bool oddOnly,double maxcost,Bag otherCycle,int *permutation);
bool findPathsExcluding(Bag &bag,int *permutation,double maxcost);
void excludeBag(Bag &bag);
void makebag(Bag &bag,ElecShortestPath &sp,int goal,double cost);
void unexcludeBag(Bag &bag);
void implementPath(ElecShortestPath sp,bool even,int origin,int goal,int *permutation);
void implementBag(Bag bag,int *permutation);
double getCost(int index,int i);
bool getExclude(int i);


#endif





