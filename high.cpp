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
struct Task {int kind; array<int,8> a;};
vector<Task> plans[262144];
void make_plan(){
 int count[13]{};
 for(int h:{5,6,12})for(int m=0;m<262144;m++)if(popcount(unsigned(m))==h&&canon(m)==m){
   count[h]++;
   int H[12],L[13],a=0,b=0;
   for(int i=0;i<18;i++)
       if(m>>i&1)H[a++]=i;
       else L[b++]=i;
   auto least=[&](int f){return (int)plans[canon(f)].size();};
   int best=-1;
   if(h!=5){
      for(int i=0;i<h;i++)for(int j=i+1;j<h;j++)
      for(int k=j+1;k<h;k++)for(int l=k+1;l<h;l++){
         int f=(1<<H[i])|(1<<H[j])|(1<<H[k])|(1<<H[l]);
         if(best<0||least(f)<least(best))best=f;
      }
   }
   for(int t=0;t<(h==5?2:1);t++){
      int f=h==5?m^(1<<H[t]):best;
      int g=canon(f),r=0;
      while(rot(f,r)!=g){r+=6;check(r<18);}
      int index[18],z=0;
      for(int i=0;i<18;i++)if(!(g>>i&1))index[i]=z++;
      auto pos=[&](int x){
         check(!(f>>x&1));return index[(x+r)%18];
      };
      if(h==5){
         for(int i=0;i<13;i++)for(int j=i+1;j<13;j++){
            int p=i<4?0:1+(i-4)/3,q=j<4?0:1+(j-4)/3;
            if(p==q)plans[g].push_back({1,{pos(H[t]),pos(L[i]),pos(L[j])}});
         }
      }else{
         Task u{};u.kind=h==6?2:12;int out=0;
         for(int x=0;x<18;x++)if((m^f)>>x&1)u.a[out++]=pos(x);
         if(h==6){
            for(int i=0;i<9;i++){u.a[2]=pos(L[i]);plans[g].push_back(u);}
         }else plans[g].push_back(u);
      }
   }
 }
 check(count[5]==2856&&count[6]==6198&&count[12]==6198);
}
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
      if(word.weight>4)break;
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
 // Index the exact residual; keep a separate record list per full key.
 struct Bucket{K key;unsigned first,next;};
 struct Node{unsigned value,prev;};
 vector<Node> pool;
 vector<Bucket> buckets;
 vector<unsigned> head;
 vector<U> seen;
 unsigned mask,filter;
 static U hash(K key){
    U r=U(key>>8)^(U(key>>72)*0x9e3779b97f4a7c15ULL);
    r^=r>>26;
    r*=0x94d049bb133111ebULL;
    return r^(r>>32);
 }
 void init(unsigned n){
    mask=bit_ceil(n)-1;
    head.assign(mask+1,0);
    seen.assign((mask+1)/4,0);filter=seen.size()-1;
    pool.clear();pool.reserve(n+1);pool.push_back({});
    buckets.clear();buckets.reserve(n+1);buckets.push_back({});
 }
 void add(K key,unsigned code){
    U h=hash(key);
    seen[(h>>32)&filter]|=U(1)<<(h>>58);
    unsigned &s=head[h&mask];
    unsigned t=s;
    while(t&&buckets[t].key!=key)t=buckets[t].next;
    if(!t){
       t=buckets.size();buckets.push_back({key,0,s});s=t;
    }
    auto& b=buckets[t];
    pool.push_back({code,b.first});b.first=pool.size()-1;
 }
 template<class Func> inline void probe(K key,Func visit){
    U h=hash(key);
    if(!((seen[(h>>32)&filter]>>(h>>58))&1))return;
    for(unsigned k=head[h&mask];k;k=buckets[k].next){
       K z=key^buckets[k].key;
       if(z&&z<256)
          for(unsigned j=buckets[k].first;j;j=pool[j].prev)visit(pool[j].value);
    }
 }
 template<class Func> inline void batch(K z,int i,int lo,int hi,Func visit){
    for(int j=lo;j<hi;j++){
       U h=hash(z^keys[i][j]);
       __builtin_prefetch(&seen[(h>>32)&filter],0,0);
    }
    for(int j=lo;j<hi;j++)
       probe(z^keys[i][j],[&](unsigned c){visit(j,c);});
 }
 void query10(int i,int j,int k,int h){
     int p0=h>=1?32:0,q0=h==2?32:0;
     int p1=p0?140:32,q1=q0?140:32;
     stat[10].probed+=(p1-p0)*(q1-q0)*32;
     for(int p=p0;p<p1;p++)for(int q=q0;q<q1;q++)
       batch(keys[i][p]^keys[j][q],k,0,32,[&](int r,int c){
          int a[]={i,j,k,c>>23,(c>>14)&15,(c>>5)&15};
          int b[]={p,q,r,(c>>18)&31,(c>>9)&31,c&31};test(10,a,b);
       });
 }
 void query12(int *a){
    init(32*32*32*32);
    for(int p=0;p<32;p++)for(int q=0;q<32;q++)for(int r=0;r<32;r++)for(int t=0;t<32;t++){
       add(keys[a[0]][p]^keys[a[1]][q]^keys[a[2]][r]^keys[a[3]][t],p<<15|q<<10|r<<5|t);
       stat[12].stored++;
    }
    stat[12].probed+=32*32*32*32;
    for(int p=0;p<32;p++)for(int q=0;q<32;q++)for(int r=0;r<32;r++)
      batch(keys[a[4]][p]^keys[a[5]][q]^keys[a[6]][r],a[7],0,32,[&](int s,int c){
         int b[]={c>>15,(c>>10)&31,(c>>5)&31,c&31,p,q,r,s};
         test(12,a,b);
      });
 }
 void high(){
   init(364*32*32*32);
   for(int i=0;i<14;i++)for(int j=i+1;j<14;j++)for(int k=j+1;k<14;k++)
   for(int p=0;p<32;p++)for(int q=0;q<32;q++)for(int r=0;r<32;r++){
      add(keys[i][p]^keys[j][q]^keys[k][r],((i*32+p)<<18)|((j*32+q)<<9)|(k*32+r));
      stat[10].stored++;
   }
   for(int i=0;i<11;i++)for(int j=i+1;j<11;j++)for(int k=j+1;k<11;k++)query10(i,j,k,0);
   for(auto &u:plans[F])if(u.kind<3)query10(u.a[0],u.a[1],u.a[2],u.kind);
   for(int i=0;i<14;i++)for(int j=i+1;j<14;j++)for(int k=j+1;k<14;k++)for(int l=k+1;l<14;l++)if(i/7==l/7){
      stat[11].probed+=32*32*32*32;
      for(int p=0;p<32;p++)for(int q=0;q<32;q++)for(int r=0;r<32;r++)
        batch(keys[i][p]^keys[j][q]^keys[k][r],l,0,32,[&](int t,int c){
           int a[]={i,j,k,l,c>>23,(c>>14)&15,(c>>5)&15};
           int b[]={p,q,r,t,(c>>18)&31,(c>>9)&31,c&31};test(11,a,b);
        });
   }
   for(auto &u:plans[F])if(u.kind==12)query12(u.a.data());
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
 make_plan();
 if(argc==2&&string(argv[1])=="--plan"){
   for(int f=0;f<262144;f++)for(auto &u:plans[f]){
      printf("%d %d",f,u.kind);
      for(int i=0;i<(u.kind==12?8:3);i++)printf(" %d",u.a[i]);
      puts("");
   }
   return 0;
 }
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
    y.high();y.report(10,12);
 }
 puts("DONE 10-12");
}
