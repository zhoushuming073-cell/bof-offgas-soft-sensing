// Segment value functions are concave piecewise linear. Each new breakpoint
// is a translated old breakpoint or a translated maximizer, clipped to the box.
#include <algorithm>
#include <cmath>
#include <vector>
using namespace std;
extern "C" int oracle(int n, double U,double d,double target,const double*y,const double*a,double*front){
 const double inf=1e80;int m=n+2;
 vector<double> E(m*m,inf);
 for(int p=-1;p<n;p++){
  vector<double> x;
  for(double b:{0.,U,p<0?0.:y[p]})for(int k=-int(U/d)-1;k<=int(U/d)+1;k++){
   double u=b+k*d;if(u>=0&&u<=U)x.push_back(u);
  }
  sort(x.begin(),x.end());x.erase(unique(x.begin(),x.end(),[](double a,double b){return abs(a-b)<1e-9;}),x.end());
  int l=x.size();vector<double> v(l,0),g(l);
  if(p>=0)for(int t=0;t<l;t++)if(abs(x[t]-y[p])>1e-9)v[t]=-inf;
  for(int q=p+1;q<n;q++){
   for(int t=0;t<l;t++){
    g[t]=-inf;
    for(int s=0;s<l;s++)if(abs(x[t]-x[s])<=d+1e-9)g[t]=max(g[t],v[s]);
   }
   int j=lower_bound(x.begin(),x.end(),y[q])-x.begin();j=min(j,l-1);
   double cost=g[j];
   if(j>0&&abs(x[j]-y[q])>1e-9){
    if(abs(x[j-1]-y[q])<1e-9)cost=g[j-1];
    else cost=g[j-1]+(g[j]-g[j-1])*(y[q]-x[j-1])/(x[j]-x[j-1]);
   }
   if(cost< -1e-5)return -2;
   E[(q+1)*m+p+1]=max(0.,cost);
   for(int t=0;t<l;t++)v[t]=g[t]+a[q]*(x[t]-y[q]);
  }
  E[(n+1)*m+p+1]=*max_element(v.begin(),v.end());
 }
 vector<double> prev(m,inf),next(m);prev[0]=0;
 for(int k=0;k<=n;k++){
  fill(next.begin(),next.end(),inf);
  for(int q=k+1;q<m;q++){
    for(int p=k;p<q;p++)next[q]=min(next[q],prev[p]+E[q*m+p]);
  }
  front[k]=next[n+1];
  if(front[k]<target-1e-8)return k;
  prev.swap(next);
 }
 return -1;
}
