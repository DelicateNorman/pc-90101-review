// Exhaust the tie and prefix cases in the five-block proof of #1743.
// Build masks independently of its generator. No input files.
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <iostream>
#ifdef NDEBUG
#error Enable assertions
#endif
using namespace std;
using U=unsigned;
U rot(U x){return ((x&4095)<<6)|(x>>12);}
U top(U x,int n){
    while(popcount(x)>n)x&=x-1;
    return x;
}
bool meet[8192]{};
int main(){
    for(U m=0;m<8192;m++)if(popcount(m)==4){
        for(int omit=0;omit<13;omit++)if(m>>omit&1){
            int c[3]={};
            for(int j=0;j<13;j++)if(j!=omit&&(m>>j&1))c[j%3]++;
            for(int k=0;k<3;k++)if(c[k]>=3||(c[k]==2&&c[(k+1)%3]))meet[m]=true;
        }
        assert(meet[m]);
    }
    array<long,13> count{};
    for(U w=0;w<(1u<<18);w++){
        int s=popcount(w);
        if(s<10||s>12)continue;
        for(U e=w;;e=(e-1)&w){
            int h=popcount(e);
            if((s==10&&h==6)||(s==11&&h<=3)||(s==12&&h==0)){
                U best=0,L=0,H=0,W=w,E=e;
                for(int k=0;k<3;k++){
                    U f=h==6?top(E,5):(E|top(W^E,5-h));
                    if(f>best){best=f;L=(W^E)&~f;H=E&~f;}
                    W=rot(W);E=rot(E);
                }
                assert(popcount(best)==5&&best>rot(best)&&best>rot(rot(best)));
                int i=0;U lows=0;
                for(int k=0;k<18;k++)if(!(best>>k&1)){
                    if(L>>k&1)lows|=1u<<i;
                    i++;
                }
                if(s==10){
                    assert(popcount(H)==1&&H<(best&-best));
                    assert(popcount(lows)==4&&meet[lows]);
                }else{
                    U f=best;
                    if(s==11)for(int k=0;k<3;k++)f&=f-1;
                    int eligible=countr_zero(f)-(s==11?3:0);
                    assert(H==0&&popcount(lows)==s-5&&int(bit_width(lows))<=eligible);
                    U left=lows^top(lows,s-8);
                    assert(int(bit_width(left))<=eligible-(s-8)&&countr_zero(lows^left)>=3);
                }
                count[s]++;
            }
            if(!e)break;
        }
    }
    for(int j=10;j<=12;j++)cout<<j<<' '<<count[j]<<" cases passed\n";
}
