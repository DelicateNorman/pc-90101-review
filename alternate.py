"""Generate alternate kernels for the case-7 enumeration."""
from pathlib import Path

def transform(name,marker):
    s = '#include <bitset>\n'+Path(name+'.cpp').read_text()
    s = s[:s.index('void generate(')] + local + s[s.index('void readinput()'):]
    s = s.replace('if(!v)generate(v,0,0,0,0);','reverse(e[v],e[v]+48); if(!v)locals_alt(v);')
    s = s[:s.index('struct A{')] + s[s.index('struct Result'):]
    s = s.replace('struct System{', elim+'\nstruct System{')
    s = s.replace('for(int i=0;i<192;i++)lin.put(single(e[fr[i/48]][i%48],i));','lin.setup(fr);')
    s = s[:s.index('      A c=single')] + '      cols[j]=lin.project(e[out[i]][j]);\n' + s[s.index('    }\n    for(W word:'):]
    s = s[:s.index('    for(int t=0;t<n;t++){')] + '''    V base=v;
    for(V w0:lin.span){
      v=base^w0;
''' + s[s.index('      int total=w+wt(v);'):]
    start=' // Index the exact residual;' if ' // Index the exact residual;' in s else ' struct Node'
    lookup = table if name in ('low','seven') else grouped
    s = s[:s.index(start)] + lookup + s[s.index(marker):]
    s = s.replace('int total=w+wt(v);','int total=w+int(bitset<64>(v[2]).count()+bitset<64>(v[1]).count()+bitset<64>(v[0]).count());')
    assert s.count('lin.setup') == s.count('lin.project') == s.count('locals_alt(v);') == 1
    Path('alt_'+name+'.cpp').write_text(s)


local=r'''// Enumerate supports of a fixed cardinality by the next-integer rule.
void locals_alt(int v){
 for(int k=1;k<=7;k++){
    U x=(U(1)<<k)-1;
    while(x<(U(1)<<48)){
       int sy=0;
       for(U z=x;z;z&=z-1)sy^=e[v][countr_zero(z)].label;
       if(!sy)local[v].push_back({x,k});
       U a=x&(-x),b=x+a;
       x=b|(((b^x)>>2)/a);
    }
 }
}
'''
elim=r'''// Independent equation solver: row-reduce [free | identity] on check rows,
// starting at the last free variable. For a given outside syndrome this yields
// one solution, the remaining consistency checks, and the nullspace.
struct Elim {
 using Row=bitset<456>;
 Row a[264];
 int r=0,piv[264];
 vector<V> ker,span;
 int lab[192];
 int corr_tag(V v) {
    int t=0;
    for(int j=0;j<192;j++)if(bit(v,j))t^=lab[j];
    return t;
 }
 void setup(int* fr){
    for(int i=0;i<264;i++)a[i].set(192+i);
    for(int j=0;j<192;j++){
       Edge x=e[fr[j/48]][j%48];
       lab[j]=x.tag;
       for(int i=0;i<12;i++){
          a[12*(j/48)+i][j]=(x.label>>i)&1;
          a[48+12*x.dst+i][j]=(x.val>>i)&1;
       }
    }
    bool basic[192]{};
    for(int j=191;j>=0;j--){
       int p=r;
       while(p<264&&!a[p][j])p++;
       if(p==264)continue;
       swap(a[r],a[p]);
       for(int i=0;i<264;i++)if(i!=r&&a[i][j])a[i]^=a[r];
       basic[j]=true;piv[r++]=j;
    }
    span.push_back({});
    for(int j=0;j<192;j++)if(!basic[j]){
       V v{};
       flip(v,j);
       for(int i=0;i<r;i++)if(a[i][j])flip(v,piv[i]);
       check(!corr_tag(v));
       ker.push_back(v);
       int n=span.size();
       for(int t=0;t<n;t++)span.push_back(span[t]^v);
    }
    check(r>=168);
 }
 Data project(Edge x){
    Row b;
    for(int i=0;i<12;i++)if((x.val>>i)&1)b.set(240+12*x.dst+i);
    V v{};
    for(int i=0;i<r;i++)if((a[i]&b).count()%2)flip(v,piv[i]);
    K residual=0;
    for(int i=r;i<264;i++)if((a[i]&b).count()%2)residual|=K(1)<<(i-r);
    return {(residual<<8)|(x.tag^corr_tag(v)),v};
 }
};'''
table=r''' // One slot per distinct residual; nodes carry codes and tags separately.
 struct Node {unsigned value,link;};
 struct Bucket {U lo;unsigned hi,first;};
 vector<Bucket> slots;
 vector<Node> nodes;
 vector<U> seen;
 unsigned filter;
 void init(unsigned budget){
    check(budget<(1u<<24));
    slots.assign(budget+budget/3+1,Bucket{});
    nodes.clear();nodes.reserve(budget+1);nodes.push_back({});
    seen.assign(bit_ceil(budget)/4,0);
    filter=seen.size()-1;
 }
 void init(int,unsigned budget){init(budget);}
 static U mix(K r){
    U h=U(r)^(U(r>>64)*0xa0761d6478bd642fULL);
    h^=h>>21;
    h*=0xd6e8feb86659fd93ULL;
    return h^(h>>32);
 }
 unsigned findslot(K r,U h)const{
    unsigned k=((h>>32)*slots.size())>>32;
    while(slots[k].first && (slots[k].lo!=U(r)||slots[k].hi!=unsigned(r>>64))){
       k++;if(k==slots.size())k=0;
    }
    return k;
 }
 void add(K key,unsigned code){
    K r=key>>8;
    U h=mix(r);
    seen[h&filter]|=U(1)<<(h>>58);
    auto& b=slots[findslot(r,h)];
    b.lo=U(r);b.hi=unsigned(r>>64);
    check(nodes.size()<(1u<<24));
    nodes.push_back({code,b.first|(unsigned(key)<<24)});b.first=nodes.size()-1;
 }
 template<class Func> inline void probe(K key,Func visit){
    K r=key>>8;
    U h=mix(r);
    if(!((seen[h&filter]>>(h>>58))&1))return;
    for(unsigned j=slots[findslot(r,h)].first;j;j=nodes[j].link&0xffffffu)
      if((nodes[j].link>>24)!=(key&255))visit(nodes[j].value);
 }
 template<class Func> inline void batch(K z,int i,int lo,int hi,Func visit){
    for(int j=lo;j<hi;j++){
       U h=mix((z^keys[i][j])>>8);
       __builtin_prefetch(&seen[h&filter],0,0);
    }
    for(int j=lo;j<hi;j++)
       probe(z^keys[i][j],[&](unsigned c){visit(j,c);});
 }
'''

# When long chains contain many copies of a single tag we can skip
# them in one step. Both forms keep every tuple, with the same keys.
grouped = table.replace('struct Node {unsigned value,link;};', '''struct Node {unsigned value,link;};
 struct Label {unsigned tag,head,next;};
 vector<Label> labels;''')
grouped = grouped.replace('    nodes.clear();','''    labels.clear();labels.reserve(budget+1);labels.push_back({});
    nodes.clear();''')
grouped = grouped.replace('''    nodes.push_back({code,b.first|(unsigned(key)<<24)});b.first=nodes.size()-1;''','''    unsigned tag=key&255;
    unsigned i=b.first;
    while(i&&labels[i].tag!=tag)i=labels[i].next;
    if(!i){
       i=labels.size();labels.push_back({tag,0,b.first});b.first=i;
    }
    auto &z=labels[i];
    nodes.push_back({code,z.head});z.head=nodes.size()-1;''')
grouped = grouped.replace('''    for(unsigned j=slots[findslot(r,h)].first;j;j=nodes[j].link&0xffffffu)
      if((nodes[j].link>>24)!=(key&255))visit(nodes[j].value);''','''    for(unsigned i=slots[findslot(r,h)].first;i;i=labels[i].next)
      if(labels[i].tag!=(key&255))
       for(unsigned j=labels[i].head;j;j=nodes[j].link)visit(nodes[j].value);''')

if __name__=='__main__':
    for name, marker in [('low',' void low(){'),('seven',' void seven(){'),('middle',' void middle(){'),('high',' void query10(')]:
        transform(name,marker)
