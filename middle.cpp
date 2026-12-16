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
      if(word.weight>5)break;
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
 void middle(){
    init(91*(140*140+2*672*32));
    for(int i=0;i<14;i++)for(int j=i+1;j<14;j++)
    for(int p=0;p<812;p++)for(int q=0;q<last[8-local[out[i]][p].weight];q++){
       add(keys[i][p]^keys[j][q],((i*1024+p)<<14)|(j*1024+q));
       stat[8].stored++;
    }
    // The pair with smaller initial index is queried.
    for(int i=0;i<14;i++)for(int j=i+1;j<14;j++)
    for(int p=0;p<812;p++){
       int n=last[8-local[out[i]][p].weight];
       stat[8].probed+=n;
       batch(keys[i][p],j,0,n,[&](int q,int c){
          if(i>=(c>>24))return;
          int a[]={i,j,c>>24,(c>>10)&15},b[]={p,q,(c>>14)&1023,c&1023};test(8,a,b);
       });
    }
    init(91*140*140);
    for(int i=0;i<14;i++)for(int j=i+1;j<14;j++)
    for(int p=0;p<140;p++)for(int q=0;q<140;q++){
       add(keys[i][p]^keys[j][q],((i*256+p)<<12)|(j*256+q));
       stat[9].stored++;
    }
    for(int i=0;i<14;i++)for(int j=i+1;j<14;j++)for(int k=j+1;k<14;k++)if(i/7==k/7){
       stat[9].probed+=140*140*140;
       for(int p=0;p<140;p++)for(int q=0;q<140;q++){
          batch(keys[i][p]^keys[j][q],k,0,140,[&](int r,int c){
             int a[]={i,j,k,c>>20,(c>>8)&15},b[]={p,q,r,(c>>12)&255,c&255};test(9,a,b);
          });
       }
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
    y.middle();y.report(8,9);
 }
 puts("DONE 8-9");
}
