#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <random>
#include <vector>
using namespace std;
int rk(vector<uint64_t> a) {
 uint64_t base[64]={};int r=0;
 for(auto x:a)while(x){int k=63-__builtin_clzll(x);if(base[k])x^=base[k];else{base[k]=x;++r;break;}}
 return r;
}
int main(int argc,char**argv){
 if(argc!=5)return 2;
 ifstream f(argv[1]);ofstream out(argv[2]);double seconds=stod(argv[3]);uint64_t seed=stoull(argv[4]);mt19937_64 rng(seed);
 int n,d,t;f>>n>>d>>t;vector<vector<uint64_t>> ker(d,vector<uint64_t>(n));
 for(auto&row:ker)for(auto&x:row)f>>x;
 vector<vector<uint64_t>> initial(t,vector<uint64_t>(n));for(auto&row:initial)for(auto&x:row)f>>x;
 vector<vector<uint64_t>> best=initial;vector<int> best_rank(t),current_rank(t);for(int j=0;j<t;++j)best_rank[j]=rk(best[j]);
 auto deadline=chrono::steady_clock::now()+chrono::milliseconds((int)(seconds*1000));uint64_t attempts=0;
 vector<uint64_t> cur(n),next(n);
 while(chrono::steady_clock::now()<deadline){
  int j=rng()%t;cur=best[j];int rank=best_rank[j];
  for(int s=0;s<1200;++s){
   next=cur;int moves=1;if((rng()&15)==0)moves=2;if((rng()&255)==0)moves=4;
   for(int z=0;z<moves;++z){auto&k=ker[rng()%d];for(int i=0;i<n;++i)next[i]^=k[i];}
   int nr=rk(next);++attempts;
   // Plateau walks plus occasional escapes. Re-start from the best exact
   // representative after each bounded walk, preserving its nullspace coset.
   double temp=(s%300)<220?.18:.65;
   if(nr<=rank || (double)(rng()>>11)*0x1.0p-53<exp((rank-nr)/temp)){cur=next;rank=nr;}
   if(nr<best_rank[j]){best[j]=next;best_rank[j]=nr;cerr<<"target "<<j<<" rank "<<nr<<" attempts "<<attempts<<"\n";}
  }
 }
 out<<n<<" "<<t<<" "<<attempts<<"\n";
 for(int j=0;j<t;++j){out<<best_rank[j];for(auto x:best[j])out<<" "<<x;out<<"\n";}
}
