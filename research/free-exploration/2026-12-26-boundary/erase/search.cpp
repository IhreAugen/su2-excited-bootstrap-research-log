// Lift monochromatic paths during backtracking. Each revisit must give the same lift.
#include <cstdlib>
#include <algorithm>
#include <array>
#include <vector>
#include <iostream>
#include <cstdint>
using namespace std;
using Q=array<int,3>;
Q operator+(Q a,Q b){for(int i=0;i<3;i++)a[i]+=b[i];return a;}
Q operator-(Q a,Q b){for(int i=0;i<3;i++)a[i]-=b[i];return a;}
int L=2,n,m,maxSize;
struct E{int k;Q delta;};
vector<vector<E>> g;
vector<int> color,hist,order;
vector<Q> pos;
int idx(Q x,int a){int k=0;for(int v:x)k=k*L+(v+4*L)%L;return 3*k+a;}
int64_t visits=0;
bool valid(int i){
 hist.clear();hist.push_back(i);pos[i]={0,0,0};bool ok=true;
 for(int x=0;ok&&x<(int)hist.size();x++){
   int u=hist[x];
   for(auto e:g[u])if(color[e.k]==color[i]){
      Q p=pos[u]+e.delta;
      if(pos[e.k][0]==99999){if((int)hist.size()>=maxSize){ok=false;break;}
        hist.push_back(e.k);pos[e.k]=p;}
      else if(pos[e.k]!=p){ok=false;break;}
   }
 }
 for(int j:hist)pos[j][0]=99999;
 return ok;
}
bool dfs(int w,int highest){
 visits++;if(w==n)return true;
 int i=order[w];
 for(int j=0;j<min(m,highest+2);j++){
   color[i]=j;if(valid(i)&&dfs(w+1,max(highest,j)))return true;
 }
 color[i]=-1;return false;
}
int main(int argc,char**argv){
 if(argc!=4){cerr<<"search period colors max_size\n";return 2;}
 L=atoi(argv[1]);m=atoi(argv[2]);maxSize=atoi(argv[3]);
 if(L<2 || L>10 || m<1 || m>9 || maxSize<1)return 2;
 n=3*L*L*L;g.resize(n);color.assign(n,-1);pos.assign(n,Q{99999,0,0});
 for(int i=0;i<n;i++)order.push_back(i);
 for(int v=0;v<n/3;v++)for(int i=0;i<3;i++)for(int j=0;j<i;j++){
    Q p{v/L/L,v/L%L,v%L},a=p,b=p;a[i]++;b[j]++;
    Q xy[4]={p,p,a,b};int dirs[4]={i,j,j,i};
    for(int k=0;k<4;k++)for(int l=0;l<4;l++)if(k!=l)
       g[idx(xy[k],dirs[k])].push_back({idx(xy[l],dirs[l]),xy[l]-xy[k]});
 }
 color[0]=1;for(int i=1;i<n;i++){
    int best=-1,k=0;
    for(int j=i;j<n;j++){
       int s=0;
       for(auto e:g[order[j]])if(color[e.k]>=0)s++;
       if(s>best){k=j;best=s;}
    }
    swap(order[i],order[k]);
    color[order[i]]=1; // assign visited
 }
 fill(color.begin(),color.end(),-1);
 bool z=dfs(0,-1);cout<<L<<" "<<m<<" "<<maxSize<<" "<<z<<" visits "<<visits<<endl;
 if(z){for(int i=0;i<n;i++)cout<<color[i]<<((i%3==2&&i+1<n)?" ":"");cout<<endl;}
}
