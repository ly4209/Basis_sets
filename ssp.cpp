#include<iostream>
#include<fstream>
#include<string>
#include<cmath>
#include<cstdlib>
#include<iomanip>
#include<set>
#include<queue>
#include<algorithm>
#include"myheader.h"
//#include"class.h"
#include"ssp.h"
using namespace std;


	double Bag::getCost(){return cost;}
	bool Bag::contains(int index){return (*this).index[index];}
	void Bag::setContains(int index){ (*this).index[index]=true;}
	int Bag::getFirst(){return first;}
	void Bag::setFirst(int first){(*this).first=first;}
	int Bag::getNext(int index){return next[index];}
	void Bag::setNext(int index,int next){(*this).next[index]=next;}
	bool Bag::overlaps(Bag &other)
	{
		for(int i=0;i<M;i++)
			if((*this).index[i]&&other.index[i]) return true;
		return false;
	}

	
	    
    
	   int ElecShortestPath::getPrev(int i,bool even) 
	   { if(even) return labels[i][1].getPrev();
	     else return labels[i][0].getPrev();}
       double ElecShortestPath::getDist(int i,bool even) 
	   { if(even) return labels[i][1].getDist();
	     else return labels[i][0].getDist();}
       int ElecShortestPath::getDepth(int i,bool even) 
	   { if(even) return labels[i][1].getDepth();
	     else return labels[i][0].getDepth();}
       bool ElecShortestPath::isLabelled(int i,bool even) 
	   { if(even) return labels[i][1].hasFixedLabel();
	     else return labels[i][0].hasFixedLabel();}
	   bool ElecShortestPath::inPath(int target,int leaf,bool leafEven)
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
	   bool ElecShortestPath::isGoal(int nodeIndex,double dist,int depth)
	   {
		   if(dist<0) return true;
		   return false;
	   }	  
    
	   int ElecShortestPath::findpathfrom(int source)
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

bool ssp(struct evector *home,struct evector *target,int start,int end,int *order,double maxcost)
{
	if(end-start<=2) return 0;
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
	bool temp=findpath(false,maxcost,NULL,permutation);
	for(i=0;i<k;i++) order[i+start]=permutation[i]+start;
	for(i=0;i<k;i++) delete dismatrix[i];
	delete []dismatrix; dismatrix=NULL;
	delete []exclude; exclude=NULL;
	delete []permutation; permutation=NULL;
	return temp;
}

bool findpath(bool oddOnly,double maxcost,Bag otherCycle,int *permutation)
{
	int i,j;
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
						double totalcost=sp.getDist(j,even)+getCost(j,i);
						//cout<<sp.getDist(j)<<" "<<getCost(j,i)<<" "<<totalcost<<endl;
		            	if(totalcost<maxcost)
				{
					    	if(even&&!oddOnly)
						{ //cout<<"Found -ve cost even permutation. "<<totalcost<<endl; 
						      implementPath(sp,even,i,j,permutation);
                                                      //cost=totalcost; 
						      return true;}
			            	if(!even&&oddOnly)
					{ //cout<<"Found complementary odd permutation. "<<totalcost<<endl; 
					          implementBag(otherCycle,permutation);
					          implementPath(sp,even,i,j,permutation);
					          //cost=totalcost;
                                                  return true;}
		        	    	if(!oddOnly)
					{								
						Bag bag(totalcost);
			             	        makebag(bag,sp,j,totalcost);				        
			        	     	oddCycles.insert(bag);			       
					}
				}
                                //cost=totalcost;
			        }
			        }
			}
		}
	}
	if(oddOnly) { return false;}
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
                //double oddcost=0.0;
		set<Bag>::iterator it;
		it=oddCycles.begin();
		//cout<<"move to this"<<endl;
		Bag bag(0.0);
		bag=*it;
		//cout<<"erase?"<<endl;
		oddCycles.erase(it++);
		//cout<<"erase done"<<endl;
		if(findPathsExcluding(bag,permutation,maxcost)) 
		{ //cout<<"Found -ve cost odd cycle + complementary odd path"<<endl; 
		  //bag.erase();
                  //cost=cost+oddcost; 
                  return true;}
	}
	//bag.erase();
        //cost=0.0;
	return false;
}

bool findPathsExcluding(Bag &bag,int *permutation,double maxcost)
{
	excludeBag(bag);
	if(findpath(true,-bag.getCost()+maxcost,bag,permutation)) return true;
	unexcludeBag(bag);
	return false;
}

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

double getCost(int index,int i)
{
		   if(index==i||exclude[i]) return 999999.0;
		   return dismatrix[index][i]-dismatrix[index][index];
}

bool getExclude(int i){return exclude[i];}
