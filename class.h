#ifndef class_h
#define class_h

#include<iostream>
#include<string>
#include<cmath>
#include<cstdlib>
#include<set>
#include<queue>
#include<algorithm>
#include"ssp.h"
using namespace std;

extern int M;
extern bool *exclude;
extern double **dismatrix;

//class Bag;
//class ElecShortestPath;
double getCost(int index,int i)
{
		   if(index==i||exclude[i]) return 999999.0;
		   return dismatrix[index][i]-dismatrix[index][index];
}
	   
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
	/*~Bag()
	{
		cout<<"destroy bag "<<flag<<endl;
		//delete []index; index=NULL;
	}
	void erase()
	{ delete []index; index=NULL; }
	void print()
	{cout<<flag<<" "<<cost<<" "; for(int i=0;i<N;i++) cout<<index[i]<<" "; cout<<endl; }
	*/
	double getCost(){return cost;}
	bool contains(int index){return (*this).index[index];}
	void setContains(int index){ (*this).index[index]=true;}
	int getFirst(){return first;}
	void setFirst(int first){(*this).first=first;}
	int getNext(int index){return next[index];}
	void setNext(int index,int next){(*this).next[index]=next;}
	bool overlaps(Bag &other)
	{
		for(int i=0;i<M;i++)
			if((*this).index[i]&&other.index[i]) return true;
		return false;
	}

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
		void printlabel(){cout<<index<<" "<<prev<<" "<<dist<<" "<<depth<<" "<<fixedLabel<<endl;}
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
		int compareTo(Label o){ return compare((*this), o);}
	};
    
    /** The number of dest nodes */
	protected:
		int n;
		double cost;

    /** The cost of travel between nodes */
        //CostFunc cost;

    /** The labels on nodes - including prev node on path, and distance */
        //Label **labels;
		Label labels[100][2];

    /** Create a shortest path builder object */
    public:
		ElecShortestPath (/*double cost*/)
		{
			//(*this).cost = cost;
			n = M;//cost.getNumNodes();
			//int b=2;
			//Label labels[100][2];
			//labels = new Label*[N];
			//for(int i=0;i<N;i++) labels[i]=new Label[b];
		}
		/*~ElecShortestPath()
		{
			for(int i=0;i<N;i++) delete []labels[i];
			delete []labels; labels=NULL;
		}*/
	   int getPrev(int i,bool even) 
	   { if(even) return labels[i][1].getPrev();
	     else return labels[i][0].getPrev();}
       double getDist(int i,bool even) 
	   { if(even) return labels[i][1].getDist();
	     else return labels[i][0].getDist();}
       int getDepth(int i,bool even) 
	   { if(even) return labels[i][1].getDepth();
	     else return labels[i][0].getDepth();}
       bool isLabelled(int i,bool even) 
	   { if(even) return labels[i][1].hasFixedLabel();
	     else return labels[i][0].hasFixedLabel();}
	   bool inPath(int target,int leaf,bool leafEven)
	   {
		   int index=leaf;
		   bool indexEven=leafEven;
		   while(index>=0)
		   {
			   if(index==target) return true;
			   index=getPrev(index,indexEven);
			   indexEven=!indexEven;
		   }
		   return false;
	   }
	   bool isGoal(int nodeIndex,double dist,int depth)
	   {
		   if(dist<0) return true;
		   return false;
	   }	  
    /**
     * Find the shortest path from the source to a
     * goal node, or all nodes if goal is null.
     * Returns the index of the goal node found, or -1
     * if all nodes were reached
     */
	   int findpathfrom(int source)
	   {
    	int i,j;
    	//Label *labels;
    	//labels=new Label[N];
    	for(i=0;i<n;i++) 
		{ labels[i][0].inilabel(i,false); 
		  labels[i][1].inilabel(i,true);}
    	labels[source][1].setLabel(true,0,0,-1);
		//labels[source].printlabel();

    	set<Label> heap;
		heap.insert(labels[source][1]);
		
		//queue<Label> heap;
		//heap.push(labels[source]);
    	/*for(i=0;i<n;i++)
		{
     		if(compare(heap[i],labels[source])==-1) 
			{
	    		for(j=i;j<n-1;j++) shift(heap[j+1],heap[j]);
	     		shift(heap[i],labels[source]);
			}
	    	if(compare(heap[i],labels[source])==1)
			{
     			for(j=i+1;j<n-1;j++) shift(heap[j+1],heap[j]);
    			shift(heap[i+1],labels[source]);
			}
    		if(compare(heap[i],labels[source])==0) shift(heap[i],labels[source];
		}*/

	//Treeset<Label> heap=new Treeset<Label>();
	//heap.add(labels[source]);

    	double infinity=999999.0;
    	while(!heap.empty())
		{
		//Label head=heap.pollFirst();
	    	Label head;
			//head=heap.front();
			//heap.pop();
			//head.printlabel();
			set<Label>::iterator it;
     		it=heap.begin();
			head=*it;
     		heap.erase(it);
			//head.printlabel();
			int index=head.getIndex(); //index=head.index
			bool headIsEven=head.isEven();
			if(headIsEven) labels[index][1].fixLabel();
			else labels[index][0].fixLabel();       //change #index labels to be true 
		    //if(isGoal(index,labels[index].getDist(),labels[index].getDepth()))
			//{ cout<<"Is goal "<<index<<endl;return index; } //success doofus<0 or >0
    		double dist=head.getDist(); // dist=head.dist

    		for(i=0;i<n;i++)
			{
				if(i==index/*||i==source*/) continue;
				bool thisIsEven=!headIsEven;
				int iEven;
				if(thisIsEven) iEven=1;
				else iEven=0;
    			if(/*!labels[i][iEven].hasFixedLabel()&&*/!inPath(i,index,headIsEven))
				{
     				double c;
					c=getCost(index,i);
					//cout<<"c= "<<c<<" i= "<<i<<" index="<<index<<" exclude[i]="<<exclude[i]<<endl;
    				if(c<infinity)
					{
		    			double tmpdist=dist+c;
	    				if(tmpdist<labels[i][iEven].getDist())
						{
	    					//if(!heap.remove(labels[i]){}
							//set<Label>::iterator it1;
			                //it1=heap.find(labels[i]);
     		                heap.erase(labels[i][iEven]);
		    				labels[i][iEven].setLabel(thisIsEven,tmpdist,head.getDepth()+1,index);
							//cout<<"New Label: "<<endl;
							//labels[i].printlabel();
						//labels[i].setLabel(tmpdist,labels[index].depth+1,index);
	    					//if(!heap.add(labels[i]){}
						//heap.push(labels[i]);
						    heap.insert(labels[i][iEven]);
						}
					}
				}
			}
		} 
    	return -1;
	   }
};
void excludeBag(Bag &bag)
	   {
		   int i;
		   for(i=0;i<M;i++)
			   if(bag.contains(i)) exclude[i]=true;
	   }

void makebag(Bag &bag,ElecShortestPath &sp,int goal,double cost)
{
		   //Bag bag(cost);
		   int index=goal;
		   bag.setFirst(goal);
		   bool even=false;
		   while(index>=0)
		   {
			   bag.setContains(index);
			   int prev=sp.getPrev(index,even);
			   bag.setNext(index,prev);
			   index=prev;
			   even=!even;
			   //index=sp.getPrev(index);
		   }
		   return;
}

void unexcludeBag(Bag &bag)
{
	for(int i=0;i<M;i++)
		if(bag.contains(i)) exclude[i]=false;
}

void implementPath(ElecShortestPath sp,bool even,int origin,int goal,int *permutation)
{
	permutation[goal]=origin;
	int index=goal;
	while(index!=origin)
	{
		int prev=sp.getPrev(index,even);
		permutation[prev]=index;
		even=!even;
		index=prev;
	}
	
}

void implementBag(Bag bag,int *permutation)
{
	int index=bag.getFirst();
	while(true)
	{
		int prev=bag.getNext(index);
		if(prev<0)
		{
			prev=bag.getFirst();
			permutation[prev]=index;
			break;
		}
		else
		{
			permutation[prev]=index;
			index=prev;
		}
	}
}

bool getExclude(int i){return exclude[i];}
	   

#endif
