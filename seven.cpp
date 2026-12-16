// PC-90101. Read 18 x 48 records in one orientation. C++20.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <string>
#include <omp.h>
using namespace std;
using U=uint64_t;
using V=array<U,3>;
using K=__uint128_t;
template<size_t N> array<U,N> operator^(array<U,N> v,const array<U,N>&w){for(size_t i=0;i<N;i++)v[i]^=w[i];return v;}
template<size_t N> bool bit(const array<U,N>&v,int k){return (v[k/64]>>(k%64))&1;}
template<size_t N> void flip(array<U,N>&v,int k){v[k/64]^=U(1)<<(k%64);}
int wt(const V&v){return popcount(v[0])+popcount(v[1])+popcount(v[2]);}
void check(bool ok){if(!ok)abort();}
struct Edge{unsigned label,dst,val,tag,q;};
Edge e[18][48];
struct W{U support;int weight;};
vector<W> local[18];
constexpr int last[]={0,0,0,32,140,812,4620,22092};
void generate(int v,int start,int syndrome,U mask,int d){
 if(!syndrome&&d)local[v].push_back({mask,d});
 if(d==7)return;
 for(int i=start;i<48;i++)
    generate(v,i+1,syndrome^e[v][i].label,mask|(U(1)<<i),d+1);
}
void readinput(){
 for(auto& row:e)for(auto& l:row){
  check(scanf("%u%u%u%u%u",&l.label,&l.dst,&l.val,&l.tag,&l.q)==5);
  check(l.label>0&&l.label<4096&&l.dst<18&&l.val>0&&l.val<4096&&l.tag<256&&l.q<864);
 }
 for(int v=0;v<18;v++){
   if(!v)generate(v,0,0,0,0);
   else{
     for(int a=0;a<48;a++)check(e[v][a].label==e[0][a].label);
     local[v]=local[0];
   }
   sort(local[v].begin(),local[v].end(),[](W a,W b){return pair(a.weight,a.support)<pair(b.weight,b.support);});
   for(int k=1;k<=7;k++)check(count_if(local[v].begin(),local[v].end(),[k](W w){return w.weight<=k;})==last[k]);
 }
}
int rot(int m,int i){return ((unsigned(m)<<i)|(m>>(18-i)))&262143;}
int canon(int m){
 int r=m;
 for(int i=6;i<18;i+=6)r=min(r,rot(m,i));
 return r;
}
struct A{array<U,5> sy;V rep;unsigned tag;
 A operator^(const A&b)const{return {sy^b.sy,rep^b.rep,tag^b.tag};}
};
A single(Edge l,int i=-1){
 A a{};a.tag=l.tag;
 for(int k=0;k<12;k++){
    if(l.val>>k&1)flip(a.sy,48+12*l.dst+k);
    if(i>=0&&(l.label>>k&1))flip(a.sy,i/48*12+k);
 }
 if(i>=0)flip(a.rep,i);
 return a;
}
struct Elim{
 A B[264]{};
 vector<V> ker;
 A reduce(A a){
    for(int k=0;k<264;k++)if(bit(a.sy,k)&&bit(B[k].sy,k))a=a^B[k];
    return a;
 }
 void put(A a){
    a=reduce(a);
    for(int k=0;k<264;k++)if(bit(a.sy,k)){
       check(!bit(B[k].sy,k));B[k]=a;return;
    }
    check(!a.tag);
    ker.push_back(a.rep);
 }
 K key(A a){
    a=reduce(a);
    K r=0;
    for(int k=0;k<264;k++)if(!bit(B[k].sy,k))r=(r<<1)|bit(a.sy,k);
    return (r<<8)|a.tag;
 }
};
struct Result{U stored=0,probed=0,possible=0,assignments=0,boundary=0;};
struct Data{K key; V corr;};
int cut=39;
struct System{
 int F,fr[4],out[14],pos[18];
 Elim lin{};
 vector<Data> data[14];
 vector<K> keys[14];
 Result stat[14]{};
 int best[14]{};
 System(int f):F(f){
   int a=0,b=0;
   for(int v=0;v<18;v++)if(f>>v&1)fr[a++]=v;
   else{pos[v]=b;out[b++]=v;}
   check(a==4&&b==14);
   for(int i=0;i<192;i++)lin.put(single(e[fr[i/48]][i%48],i));
   check(lin.ker.size()<=24);
   for(int i=0;i<14;i++){
    Data cols[48];
    for(int j=0;j<48;j++){
      A c=single(e[out[i]][j]);
      cols[j]={lin.key(c),lin.reduce(c).rep};
    }
    for(W word:local[out[i]]){
      if(word.weight>6)break;
      Data d{};
      for(U m=word.support;m;m&=m-1){
        auto &c=cols[countr_zero(m)];
        d.key^=c.key;d.corr=d.corr^c.corr;
      }
      data[i].push_back(d);keys[i].push_back(d.key);
    }
   }
 }
 void test(int size,const int* a,const int* b){
    unsigned used=0;
    V v{};
    int w=0;
    K key=0;
    for(int k=0;k<size-4;k++){
       int i=a[k],j=b[k];
       if(used>>i&1)return;
       used|=1u<<i;
       auto &d=data[i][j];key^=d.key;v=v^d.corr;
       w+=local[out[i]][j].weight;
    }
    check(key>0&&key<256);
    auto &s=stat[size];
    s.possible++;
    int n=1<<lin.ker.size();s.assignments+=n;
    for(int t=0;t<n;t++){
      if(t)v=v^lin.ker[countr_zero((unsigned)t)];
      int total=w+wt(v);
      if(total==40)s.boundary++;
      if(total<=cut && (!best[size]||total<best[size])){
       best[size]=total;
       #pragma omp critical
       {
        printf("WORD %d F %d s %d:",total,F,size);
        for(int i=0;i<192;i++)if(bit(v,i))printf(" %d",e[fr[i/48]][i%48].q);
        for(int k=0;k<size-4;k++)for(U m=local[out[a[k]]][b[k]].support;m;m&=m-1)
          printf(" %d",e[out[a[k]]][countr_zero(m)].q);
        puts("");fflush(stdout);
       }
      }
    }
 }
 struct Node{K key; unsigned code,next;};
 vector<Node> table;
 vector<unsigned> heads;
 unsigned mask=0;
 void init(unsigned bits,unsigned cap){
    heads.assign(1u<<bits,0);mask=heads.size()-1;
    table.clear();table.reserve(cap+1);table.push_back({});
 }
 unsigned slot(K v)const{
    auto h=U(v>>8)^(U(v>>72)*0x9e3779b97f4a7c15ULL);
    return (h*0xd6e8feb86659fd93ULL>>32)&mask;
 }
 void add(K key,unsigned code){
    auto &id=heads[slot(key)];
    table.push_back({key,code,id});
    id=table.size()-1;
 }
 template<class Func> void probe(K key,Func visit){
    for(unsigned t=heads[slot(key)];t;t=table[t].next){
       auto q=key^table[t].key;
       if(q&&q<256)visit(table[t].code);
    }
 }
 void seven(){
    init(17,14*4620);
    for(int i=0;i<14;i++)for(int j=0;j<4620;j++){
       add(keys[i][j],i*8192+j);stat[7].stored++;
    }
    for(int i=0;i<14;i++)for(int j=0;j<14;j++)if(i!=j)
    for(int p=0;p<4620;p++){
       int end=p<812?(i<j?812:0):32;
       stat[7].probed+=end;
       for(int q=0;q<end;q++)
          probe(keys[i][p]^keys[j][q],[&](int c){
             int a[]={i,j,c>>13},b[]={p,q,c&8191};test(7,a,b);
          });
    }
 }
 void report(int l,int u){
    #pragma omp critical
    {
      for(int i=l;i<=u;i++){
         auto &s=stat[i];
         printf("%d %zu %d %lu %lu %lu %lu %lu %d\n",F,lin.ker.size(),i,s.stored,s.probed,s.possible,s.assignments,s.boundary,best[i]);
      }
      fflush(stdout);
    }
 }
};
int main(int argc,char**argv){
 check(argc<=3);
 int only=argc>=2?stoi(argv[1]):0;
 if(argc>=3)cut=stoi(argv[2]);
 check((only==0||(only>0&&only<262144&&popcount(unsigned(only))==4&&canon(only)==only))&&cut>=1&&cut<=40);
 readinput();
 vector<int> reps;
 for(int i=0;i<262144;i++)if(popcount(unsigned(i))==4&&i==canon(i))reps.push_back(i);
 check(reps.size()==1020);
 #pragma omp parallel for schedule(dynamic)
 for(int f:reps){
    if(only&&only!=f)continue;
    System y(f);
    y.seven();y.report(7,7);
 }
 puts("DONE 7");
}
