#include <array>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <random>
#include <vector>
using namespace std;
struct Bits { array<uint64_t,4> w{}; };
Bits operator^(Bits a,const Bits&b){for(int k=0;k<4;++k)a.w[k]^=b.w[k];return a;}
Bits operator&(Bits a,const Bits&b){for(int k=0;k<4;++k)a.w[k]&=b.w[k];return a;}
int top(const Bits&a){for(int k=3;k>=0;--k)if(a.w[k])return 64*k+63-__builtin_clzll(a.w[k]);return -1;}
struct Basis {
 array<Bits,256> rows{};array<bool,256> set{};
 int add(Bits v){int p;while((p=top(v))>=0){if(!set[p]){rows[p]=v;set[p]=true;return p;}v=v^rows[p];}return -1;}
 Bits reduce(Bits v)const{for(int p=255;p>=0;--p)if(set[p]&&(v.w[p/64]>>(p%64)&1))v=v^rows[p];return v;}
};
int main(int argc,char**argv){
 if(argc!=5)return 2;
 ifstream in(argv[1]);ofstream out(argv[2]);double seconds=stod(argv[3]);uint64_t seed=stoull(argv[4]);mt19937_64 rng(seed);
 int n,m,r;in>>n>>m>>r;if(n>63||m>63)return 3;
 vector<Bits> values(n),targets(m);Bits constant;for(auto&x:constant.w)in>>x;
 for(auto&v:values)for(auto&x:v.w)in>>x;
 for(auto&v:targets)for(auto&x:v.w)in>>x;
 Basis affine;affine.add(constant);for(auto&v:values)affine.add(v);
 auto deadline=chrono::steady_clock::now()+chrono::milliseconds((int)(1000*seconds));uint64_t trials=0;
 do {
  Basis b=affine;vector<uint64_t> masks(r);vector<Bits> left(r);
  for(int k=0;k<r;++k){masks[k]=rng()&((1ULL<<n)-1);if(!masks[k])masks[k]=1;uint64_t mask=masks[k];while(mask){int j=__builtin_ctzll(mask);left[k]=left[k]^values[j];mask&=mask-1;}for(auto&v:values)b.add(left[k]&v);}
  array<Bits,256> wb{};array<uint64_t,256> coefficients{};uint64_t answer=0;
  for(int j=0;j<m&&!answer;++j){Bits v=b.reduce(targets[j]);uint64_t comb=1ULL<<j;int p;while((p=top(v))>=0){if(!coefficients[p]){wb[p]=v;coefficients[p]=comb;break;}v=v^wb[p];comb^=coefficients[p];}if(p<0&&comb)answer=comb;}
  ++trials;
  if(answer){out<<"PASS "<<trials<<" "<<answer<<"\n";for(auto mask:masks)out<<mask<<" ";out<<"\n";return 0;}
 }while(chrono::steady_clock::now()<deadline);
 out<<"MISS "<<trials<<"\n";return 0;
}
