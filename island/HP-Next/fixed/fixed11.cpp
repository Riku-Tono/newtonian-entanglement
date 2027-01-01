// Fixed Clifford, 11 copies. Run check11.py after compiling this verifier.
// Fixed Clifford certificate. C++20. Binary word x | (z << Q).
#include <array>
#include <bit>
#include <algorithm>
#include <numeric>
#include <iostream>
#include <vector>
#include <unordered_map>
#include <fstream>
#include <string>
#include <cstdint>
#include <ctime>
#include <stdexcept>
using namespace std;
constexpr int Q=11, M=(1<<Q)-1;
using Rows=array<unsigned,Q>;
using I=long long;
using U=unsigned long long;
void check(bool ok){if(!ok)throw runtime_error("failed certificate check");}
int pc(unsigned u){return popcount(u);}
int yy(unsigned u){return pc((u>>Q)&u);}
int sym(unsigned a,unsigned b){return pc(((a>>Q)&b)^((b>>Q)&a))&1;}
int phase(unsigned a,unsigned b){
    int k=yy(a)+yy(b)-yy(a^b)+2*pc((a>>Q)&b);
    check((k&1)==0); return (k&2)?-1:1;
}
struct Basis{
    Rows rows{};
    int n=0;
    unsigned span[1<<Q];
    unsigned piv[2*Q]{};
    int sg[1<<Q];
    Basis(int q,const Rows& g,bool needphase=false):rows(g),n(q){
        span[0]=0;sg[0]=1;
        for(int i=0;i<q;i++){
            unsigned a=g[i],b=a;
            check(yy(a)%2==0);
            while(b){
                int l=countr_zero(b);
                if(!piv[l]){piv[l]=b;break;}
                b^=piv[l];
            }
            check(b!=0);
            for(int j=0;j<(1<<i);j++){
                span[j+(1<<i)]=span[j]^a;
                if(needphase) sg[j+(1<<i)]=sg[j]*phase(span[j],a);
            }
        }
    }
    bool contains(unsigned a) const{
        while(a){
            unsigned p=piv[countr_zero(a)];
            if(!p)return false;
            a^=p;
        }return true;
    }
};
#include <immintrin.h>
#include <thread>
#include <mutex>
#include <atomic>
#include <bitset>

// Real commuting bases up to permutations and local Hadamard orientations.
using Color=array<unsigned char,16>;
using Hash=unsigned long long;
using Reps=vector<Rows>;
U mix(U z){
    z+=0x9e3779b97f4a7c15ull;z=(z^(z>>30))*0xbf58476d1ce4e5b9ull;
    z=(z^(z>>27))*0x94d049bb133111ebull;return z^(z>>31);
}
__m128i lookup[1<<(2*Q)];
void prepare(){
    for(unsigned a=0;a<(1u<<(2*Q));a++){
        unsigned x=a&M,z=a>>Q;
        U h=mix(pc(x^z)+289*pc(x&z));
        Color c{};
        for(int k=0;k<Q;k++){
            int t=((x>>k)&1)+2*((z>>k)&1);
            c[k]=t?static_cast<unsigned char>(h>>(8*(t==3?2:1))):0;
        }
        lookup[a]=bit_cast<__m128i>(c);
    }
}
struct Entry{Rows g;Color c;U key;};
bool equivalent(int n,const Entry& a,const Entry& b){
    Rows p{};int budget=400;
    auto test=[&](auto&& self,int i,unsigned used)->bool{
        if(budget<=0)return false;
        if(i==n){budget--;
            unsigned piv[Q]{};
            for(int j=0;j<n;j++){
                unsigned v=a.g[j],w=0;
                for(int k=0;k<n;k++) w|=((v>>k)&((1<<Q)|1))<<p[k];
                unsigned A=(w^(w>>Q))&M;
                for(int t=0;t<n;t++){
                    unsigned z=b.g[t],B=(z^(z>>Q))&M;
                    unsigned row=(A&B)|(unsigned(sym(w,z))<<Q);
                    while(row){
                        int l=countr_zero(row);
                        if(l==Q)return false;
                        if(!piv[l]){piv[l]=row;break;}
                        row^=piv[l];
                    }
                }
            }
            return true;
        }
        for(int k=0;k<n;k++)if(a.c[i]==b.c[k]&&!(used>>k&1)){
            p[i]=k;
            if(self(self,i+1,used|(1<<k)))return true;
        }
        return false;
    };
    return test(test,0,0);
}
struct ExtensionTerm{unsigned a,c;__m128i col;};
vector<ExtensionTerm> short_coset[Q+1];
void prepare_short(){
    for(int n=1;n<=Q;n++){
        unsigned x=1u<<(n-1),z=x<<Q;
        for(unsigned u=0;u<x;u++)for(unsigned v=0;v<x;v++)if(pc(u|v)<=3){
           unsigned a=u|(v<<Q), c=pc(u&v)%2;
           short_coset[n].push_back({a,1-c,lookup[a|x|(c?z:0)]});
        }
    }
}
void children(int n,const Reps& prev,size_t lo,size_t hi,vector<Entry>& out){
    unsigned x=1u<<(n-1),z=x<<Q;
    for(size_t s=lo;s<hi;s++){
        Rows g=prev[s];Basis b(n-1,g);
        unsigned reps[1<<Q]{},red[2*Q]{};
        unsigned len=1;
        for(int j=0;j<2*Q;j++)if(j%Q<n-1&&!b.piv[j]){
            red[j]=len;
            for(unsigned i=0;i<len;i++)reps[i+len]=reps[i]|(1<<j);
            len*=2;
        }
        check(len==x);
        for(int j=2*Q-1;j>=0;j--)if(b.piv[j]){
            unsigned r=b.piv[j]^(1u<<j);
            for(;r;r&=r-1)red[j]^=red[countr_zero(r)];
        }
        unsigned rx[1<<Q]{},rz[1<<Q]{},nx[1<<Q]{};
        __m128i colors[1<<Q]{};
        for(unsigned j=1;j<x;j++){
            int k=countr_zero(j);rx[j]=rx[j&(j-1)]^red[k];rz[j]=rz[j&(j-1)]^red[k+Q];
        }
        for(auto& e:short_coset[n]){
            unsigned k=rx[e.a&M]^rz[e.a>>Q];
            colors[k]=_mm_add_epi8(colors[k],e.col);
            nx[k]+=e.c;
        }
        auto add=[&](const __m128i& c,unsigned t,unsigned w){
            Color col=bit_cast<Color>(c);
            for(int i=0;i<n-1;i++)if(col[i]<col[n-1])return;
            Rows r=g;r[n-1]=t;
            for(int i=0;i<n-1;i++)if(sym(w,g[i]))r[i]|=z;
            bool refine=false;
            for(int i=0;i<n;i++)if(count(col.begin(),col.begin()+n,col[i])>=5){refine=true;break;}
            if(refine){
                Basis child(n,r);
                __m128i cc=_mm_setzero_si128();
                for(unsigned j=0;j<2*x;j++)cc=_mm_add_epi8(cc,lookup[child.span[j]]);
                col=bit_cast<Color>(cc);
            }
            U key=0;
            for(int i=0;i<n;i++)key+=mix(col[i]);
            out.push_back({r,col,key});
        };
        struct Lift{__m128i col[2];unsigned a,small;};
        Lift active[1<<Q];
        int count=0;
        __m128i c=_mm_setzero_si128();
        for(unsigned i=0;i<x;i++){
            unsigned a=b.span[i],w=pc((a&M)|(a>>Q));
            if(w>4)continue;
            auto& v=active[count++];v.a=a;v.small=w<=3;
            v.col[0]=lookup[a];v.col[1]=(w<=3)?lookup[a|z]:_mm_setzero_si128();
            c=_mm_add_epi8(c,_mm_add_epi8(v.col[0],v.col[1]));
        }
        add(c,z,0);
        for(unsigned j=0;j<x;j++){
            unsigned w=reps[j],t=w|x|(yy(w)%2?z:0);
            __m128i acc=colors[j];unsigned nz=0;
            for(int i=0;i<count;i++){
                int h=sym(w,active[i].a);
                acc=_mm_add_epi8(acc,active[i].col[h]);
                nz+=h&active[i].small;
            }
            if(nx[j]<=nz)add(acc,t,w);
        }
    }
}
Reps extend(int n,const Reps& prev){
    vector<Entry> a,b;size_t half=prev.size()/2;
    if(n>=8){
        a.reserve(prev.size()*((1<<(n-1))/n));b.reserve(a.capacity());
        thread th([&](){children(n,prev,0,half,a);});
        children(n,prev,half,prev.size(),b);th.join();
        a.insert(a.end(),b.begin(),b.end());vector<Entry>().swap(b);
    }else children(n,prev,0,prev.size(),a);
    cout<<"q="<<n<<" after color "<<a.size()<<" "<<clock()/double(CLOCKS_PER_SEC)<<endl;
    sort(a.begin(),a.end(),[](const Entry& x,const Entry& y){return x.key<y.key;});
    Reps out;
    for(size_t l=0;l<a.size();){
        size_t r=l+1;
        while(r<a.size()&&a[r].key==a[l].key)r++;
        vector<size_t> kept;
        for(size_t i=l;i<r;i++){
            bool dup=false;
            for(size_t k:kept)if(equivalent(n,a[k],a[i])){dup=true;break;}
            if(!dup){kept.push_back(i);out.push_back(a[i].g);}
        }
        l=r;
    }
    return out;
}

// Integer tables for the conditional moment bound. Coordinates count pure Y terms.
#include <cmath>
constexpr int NC=182, V=184;
constexpr I Scale=1<<15, S2=Scale*Scale;
struct alignas(32) Raw{int a[V]{};};
struct alignas(32) Weight{I a[V]{};};
Raw mass[6],squared[6][6][12][12];
int label[NC];
void read_cuts(){
    int k=0;for(int t=0;t<6;t++)for(int i=0;i<=t;i++)for(int j=t+1;j<13;j++)label[k++]=t;
    check(k==NC);
    ifstream f("conditional11.txt");
    auto read=[&](Raw& r){for(int i=0;i<NC;i++){f>>r.a[i];check(f&&r.a[i]>=-S2&&r.a[i]<=S2);}};
    for(int y=0;y<6;y++)read(mass[y]);
    for(int y=0;y<6;y++)for(int z=y;z<6;z++)for(int v=0;v<12-2*z;v++)for(int x=0;x<=v;x++)read(squared[y][z][v][x]);
}
void add(Weight& w,const Raw& raw,int factor){
    for(int i=0;i<V;i+=4){
        __m256i coeff=_mm256_cvtepi32_epi64(_mm_loadu_si128((const __m128i*)(raw.a+i)));
        __m256i w0=_mm256_loadu_si256((const __m256i*)(w.a+i));
        __m256i u=_mm256_mul_epi32(coeff,_mm256_set1_epi32(factor));
        _mm256_storeu_si256((__m256i*)(w.a+i),_mm256_add_epi64(w0,u));
    }
}
void fwt(Weight* w,int n){
    for(int h=1;h<n;h*=2) for(int j=0;j<n;j+=2*h) for(int k=j;k<j+h;k++)
        for(int i=0;i<V;i++){
            I a=w[k].a[i],b=w[k+h].a[i];w[k].a[i]=a+b;w[k+h].a[i]=a-b;
        }
}
I conditioned(const Basis& b,bool allaxes){
    unsigned yword[1<<Q]{},D[1<<Q],Y[1<<Q],X[1<<Q],cnt=1,piv[Q]{};
    for(int j=0;j<=M;j++){
        unsigned a=b.span[j],x=a&M,z=a>>Q;
        D[j]=x^z;Y[j]=x&z;X[j]=allaxes?0:pc(x&~z);
        if(x==z&&x!=0){
            unsigned cur=x;
            while(cur){
                int i=countr_zero(cur);
                if(!piv[i]){
                    piv[i]=cur;
                    for(unsigned k=0;k<cnt;k++)yword[k+cnt]=yword[k]^cur;
                    cnt*=2;break;
                }
                cur^=piv[i];
            }
        }
    }
    check(cnt<=1024);
    vector<Weight> sums(cnt),av(cnt);
    int counts[6][6][12][12]{};
    for(unsigned h=0;h<cnt;h++){
        unsigned r=yword[h];
        add(av[h],mass[pc(r)/2],1);
        for(int j=0;j<=M;j++)if((D[j]&r)==0){
            int a=pc(Y[j])/2,c=pc(Y[j]^r)/2,v=pc(D[j]);
            counts[min(a,c)][max(a,c)][v][X[j]]++;
        }
        for(int y=0;y<6;y++)for(int z=y;z<6;z++)for(int v=0;v<12-2*z;v++)for(int x=0;x<=v;x++)
            if(int c=counts[y][z][v][x]){add(sums[h],squared[y][z][v][x],c);counts[y][z][v][x]=0;}
    }
    fwt(sums.data(),cnt);fwt(av.data(),cnt);
    I total=0;
    for(unsigned i=0;i<cnt;i++){
        I best[6]{};
        for(int k=0;k<NC;k++){
            I arg=sums[i].a[k]+I(cnt)*(M+1);
            check(arg>=0&&arg<(1ll<<52));
            I rt=I(sqrt(double(arg)));check(rt>=0&&rt<1ll<<30);
            if(rt*rt<arg)++rt;check(rt*rt>=arg);
            int t=label[k];best[t]=max(best[t],av[i].a[k]-cnt-rt*Scale);
        }
        total+=accumulate(best,best+6,0ll);
    }
    return total/cnt;
}

// Posterior bounds after extracting single-qubit factors.
struct Posterior{
    I prob=0;
    Raw means[6]{};
    unordered_map<int,Raw> matrix;
};
vector<Posterior> posteriors[Q+1];
void read_posterior(){
    ifstream f("oriented11.txt");
    auto read=[&](Raw& r){for(int i=0;i<NC;i++){f>>r.a[i];check(f&&r.a[i]>=-S2&&r.a[i]<=S2);}};
    for(int l=1;l<=Q;l++){
        int m=Q-l;
        for(int j=0;j<(l+1)*(l+2)*(l+3)/6;j++){
            Posterior p;
            f>>p.prob;check(f&&p.prob>=0&&p.prob<=S2);
            for(int y=0;y<=m;y+=2)read(p.means[y/2]);
            for(int y=0;y<=m;y+=2)for(int z=y;z<=m;z+=2)for(int v=0;v<=m-z;v++)for(int x=0;x<=v;x++)read(p.matrix[y*10000+z*200+20*v+x]);
            posteriors[l].push_back(move(p));
        }
    }
}
int singletons(const Basis& b){
    unsigned a=0;for(int j=1;j<=M;j++){
        unsigned v=b.span[j],pos=(v&M)|(v>>Q);
        if(pc(pos)==1)a|=pos;
    }
    return a;
}
I peeled(const Basis& b,int singles,bool allaxes){
    unsigned yword[1<<Q]{},cnt=1,piv[Q]{};
    for(int j=1;j<=M;j++){
        unsigned a=b.span[j],x=a&M,z=a>>Q;
        if(x==z){
            unsigned cur=x;
            while(cur){
                int i=countr_zero(cur);
                if(!piv[i]){
                    piv[i]=cur;
                    for(unsigned k=0;k<cnt;k++)yword[k+cnt]=yword[k]^cur;
                    cnt*=2;break;
                }
                cur^=piv[i];
            }
        }
    }
    int l=pc(singles),m=Q-l;
    vector<unordered_map<int,int>> counts(cnt);
    for(unsigned h=0;h<cnt;h++){
        unsigned r=yword[h];
        for(int j=0;j<=M;j++){
            unsigned a=b.span[j],x=a&M,z=a>>Q,y=x&z,d=x^z;
            if((d&(r|singles))!=0)continue;
            int ny=pc(y),ny2=pc(y^r),v=pc(d);
            counts[h][min(ny,ny2)*10000+max(ny,ny2)*200+20*v+(allaxes?0:pc(x&~z))]++;
        }
    }
    I answer=0;
    for(auto& p:posteriors[l]){
        if(!p.prob)continue;
        vector<Weight> sums(cnt),av(cnt);
        for(unsigned h=0;h<cnt;h++){
            unsigned r=yword[h];
            add(av[h],p.means[pc(r)/2],1);
            for(auto [key,k]:counts[h])add(sums[h],p.matrix.at(key),k);
        }
        fwt(sums.data(),cnt);fwt(av.data(),cnt);
        I total=0;
        for(unsigned i=0;i<cnt;i++){
            I best[6]{};
            for(int k=0;k<NC;k++){
                I arg=sums[i].a[k]+I(cnt)*(1ll<<m);
                check(arg>=0&&arg<(1ll<<52));
                I rt=I(sqrt(double(arg)));check(rt>=0&&rt<1ll<<30);
                if(rt*rt<arg)++rt;check(rt*rt>=arg);
                int t=label[k];best[t]=max(best[t],av[i].a[k]-cnt-rt*Scale);
            }
            total+=accumulate(best,best+6,0ll);
        }
        check(total<=6*S2*cnt);
        answer+=p.prob*(total/cnt)/S2;
    }
    return answer;
}

// Certification predicate and two-thread scheduler.
using Reps=vector<Rows>;
bool pass(I v){return v*10000>1168*12ll*S2;}
template<class Fun> void parallel_loop(int n,Fun func){
    atomic<int> next(0);
    auto work=[&](){
        for(;;){
            int i=next.fetch_add(1);
            if(i>=n)break;
            func(i);
        }
    };
    thread th(work);work();th.join();
}

// Orientation representatives by affine symmetry orbits.
Rows orient(Rows g,unsigned b){
    for(auto& v:g){unsigned d=(v^(v>>Q))&b;v^=d|(d<<Q);}
    return g;
}
unsigned permute(unsigned v,const Rows& p){
    unsigned ans=0;
    for(;v;v&=v-1)ans|=1u<<p[countr_zero(v)];
    return ans;
}
struct Move{Rows p;unsigned d;};
vector<unsigned> orbits(const Rows& g,unsigned fixed){
    vector<Move> moves;
    Rows id{};iota(id.begin(),id.end(),0u);
    auto symmetry=[&](const Rows& p){
        Rows piv{};
        for(int k=0;k<Q;k++)if(fixed>>k&1)piv[k]=1<<k;
        for(unsigned v:g){
            unsigned w=permute(v&M,p)|(permute(v>>Q,p)<<Q);
            unsigned A=(w^(w>>Q))&M;
            for(unsigned z:g){
                unsigned B=(z^(z>>Q))&M;
                unsigned row=(A&B)|(unsigned(sym(w,z))<<Q);
                while(row){
                    int l=countr_zero(row);
                    if(l==Q)return;
                    if(!piv[l]){piv[l]=row;break;}
                    row^=piv[l];
                }
            }
        }
        auto solve=[&](unsigned v){
            for(int k=Q-1;k>=0;k--)if(piv[k]&&(pc(v&piv[k])%2))v^=1<<k;
            return v&M;
        };
        if(p==id){
            for(int k=0;k<Q;k++)if(!piv[k])moves.push_back({p,solve(1<<k)});
        }else moves.push_back({p,solve(1<<Q)});
    };
    symmetry(id);
    for(int i=0;i<Q;i++)if(!(fixed>>i&1))
        for(int j=i+1;j<Q;j++)if(!(fixed>>j&1)){
            Rows p=id;swap(p[i],p[j]);symmetry(p);
        }
    // More coordinate symmetries are optional. A conservative cap keeps duplicates.
    Basis b(Q,g);
    array<U,Q> colors{};
    for(unsigned v:b.span){
        unsigned x=v&M,z=v>>Q;
        U h=pc(x^z)+17*pc(x&z);h*=h*0x94d049bb133111ebull+583;
        for(unsigned a=x|z;a;a&=a-1){
            int k=countr_zero(a);colors[k]+=h*(1+((x&z)>>k&1));
        }
    }
    Rows p=id;int budget=500;
    auto search=[&](auto&& self,int k,unsigned used,int moved)->void{
        if(budget<=0||moves.size()>28)return;
        if(k==Q){if(moved>=3){budget--;symmetry(p);}return;}
        if(fixed>>k&1){p[k]=k;self(self,k+1,used,moved);return;}
        for(int i=0;i<Q;i++)if(!(used>>i&1)&&colors[k]==colors[i]){
            p[k]=i;self(self,k+1,used|(1<<i),moved+(i!=k));
        }
    };
    search(search,0,fixed,0);
    vector<unsigned> out;
    unsigned queue[1<<Q];bool seen[1<<Q]{};
    for(unsigned a=0;a<=M;a++)if(!(fixed&a)&&!seen[a]){
        out.push_back(a);int size=1;queue[0]=a;seen[a]=true;
        for(int i=0;i<size;i++)for(auto& m:moves){
            unsigned next=permute(queue[i],m.p)^m.d;check((next&fixed)==0);
            if(!seen[next]){seen[next]=true;queue[size++]=next;}
        }
    }
    return out;
}

// Arbitrary subprior clipping, with a rationally checked witness.
constexpr I SG=1ll<<32, cap=1ll<<18;
using Row13=array<I,13>;
struct GM{ Row13 g[13]{};Row13 m{}; };
Row13 prior{};I priorSum;
Row13 marg[6]{};
GM matrix[6][6][12][12];
void read_gram(){
    ifstream f("gram11.txt");check(bool(f));
    for(I& x:prior){f>>x;check(f&&x>0&&x<10000000);priorSum+=x;}
    for(auto& q:marg)for(I& x:q){f>>x;check(f&&0<=x&&x<=SG);}
    for(int y=0;y<6;y++)for(int z=y;z<6;z++)for(int v=0;v<12-2*z;v++)for(int x=0;x<=v;x++)
      for(auto& q:matrix[y][z][v][x].g)for(I& m:q){f>>m;check(f&&-SG<=m&&m<=SG);}
}
I optimize(const GM& d,int h,int t,const Row13& limits){
    // Numerical search only. h is |K|. An independent integer test follows.
    double u[13],limit[13],m[13],G[13][13],gu[13]{};
    for(int i=0;i<13;i++){
        m[i]=double(d.m[i])/SG;u[i]=limit[i]=double(limits[i])/cap;
        for(int j=0;j<13;j++)G[i][j]=double(d.g[i][j])/SG*((i<=t)==(j<=t)?1:-1);
    }
    for(int i=0;i<13;i++)for(int j=0;j<13;j++)gu[i]+=u[j]*G[i][j];
    for(int iter=0;iter<24;iter++){
        double cost=0;for(int i=0;i<13;i++)cost+=u[i]*gu[i];
        double lambda=sqrt(max(cost,1.e-10));
        for(int j=0;j<13;j++){
            int i=(iter&1)?12-j:j;
            double delta=(lambda*m[i]-gu[i])/max(1.e-10,G[i][i]);
            double nu=min(limit[i],max(0.,u[i]+delta));
            delta=nu-u[i];u[i]=nu;
            if(delta!=0)for(int r=0;r<13;r++)gu[r]+=delta*G[i][r];
        }
    }
    // Only the clipped integer weights below enter the proof.
    Row13 w{};I mass=0;
    for(int i=0;i<13;i++){
        check(u[i]>=0&&u[i]<=1);
        I c=min(limits[i],I(u[i]*cap+.5));
        check(c>=0&&c<=limits[i]);
        mass+=c*d.m[i];w[i]=i<=t?c:-c;
    }
    I gram=0;
    for(int i=0;i<13;i++){
        I value=0;
        for(int j=0;j<13;j++)value+=w[j]*(d.g[i][j]/h);
        gram+=w[i]*(value/cap);
    }
    I arg=(gram/cap+(1ll<<Q)+3)*h;check(arg>=0&&arg<1ll<<55);
    I rt=I(sqrt(double(arg)));check(rt>=0&&rt<1ll<<30);
    if(rt*rt<arg)++rt;check(rt*rt>=arg);
    return max(0ll,mass/cap-1-h-rt*(1ll<<16));
}

struct Soft{I prob;Row13 limits;};
vector<Soft> soft[Q+1];
void read_soft(){
    ifstream f("soft11.txt");
    Soft a{}; a.prob=1<<20;
    for(int i=0;i<13;i++)a.limits[i]=prior[i]*cap/priorSum;
    soft[0].push_back(a);
    for(int l=1;l<=Q;l++){
        I total=0;
        for(int j=0;j<(l+1)*(l+2)*(l+3)/6;j++){
            f>>a.prob;check(f&&a.prob>=0);
            for(I& x:a.limits){f>>x;check(f&&x>=0);}
            check(accumulate(a.limits.begin(),a.limits.end(),0ll)<=cap);
            total+=a.prob;
            if(a.prob)soft[l].push_back(a);
        }
        check(total<=(1<<20));
    }
}
I kernel(const Basis& b,int mask){
    unsigned yword[1<<Q]{},D[1<<Q],Y[1<<Q],X[1<<Q],cnt=1,piv[Q]{};
    for(int j=0;j<=M;j++){
        unsigned a=b.span[j],x=a&M,z=a>>Q;
        D[j]=x^z;Y[j]=x&z;X[j]=pc(x&~z);
        if(x==z&&x!=0){
            unsigned cur=x;
            while(cur){
                int i=countr_zero(cur);
                if(!piv[i]){
                    piv[i]=cur;
                    for(unsigned k=0;k<cnt;k++)yword[k+cnt]=yword[k]^cur;
                    cnt*=2;break;
                }
                cur^=piv[i];
            }
        }
    }
    check(cnt<=1024);
    vector<GM> sums(cnt);
    int counts[6][6][12][12]{};
    for(unsigned h=0;h<cnt;h++){
        unsigned r=yword[h];
        sums[h].m=marg[pc(r)/2];
        for(int j=0;j<=M;j++)if((D[j]&(r|mask))==0){
            int a=pc(Y[j])/2,c=pc(Y[j]^r)/2,v=pc(D[j]);
            counts[min(a,c)][max(a,c)][v][X[j]]++;
        }
        for(int y=0;y<6;y++)for(int z=y;z<6;z++)for(int v=0;v<12-2*z;v++)for(int x=0;x<=v;x++)
            if(int c=counts[y][z][v][x]){for(int i=0;i<13;i++)for(int j=0;j<13;j++) sums[h].g[i][j]+=matrix[y][z][v][x].g[i][j]*c;counts[y][z][v][x]=0;}
    }

    for(unsigned a=1;a<cnt;a*=2)for(unsigned j=0;j<cnt;j+=2*a)for(unsigned k=j;k<j+a;k++){
        auto combine=[&](Row13& x,Row13& y){
            for(int i=0;i<13;i++){I u=x[i],v=y[i];x[i]=u+v;y[i]=u-v;}
        };
        combine(sums[k].m,sums[k+a].m);
        for(int i=0;i<13;i++)combine(sums[k].g[i],sums[k+a].g[i]);
    }
    I result=0;
    for(auto& p:soft[pc(mask)]){
        I total=0;for(auto& m:sums)for(int t=0;t<6;t++)total+=optimize(m,cnt,t,p.limits);
        check(total/cnt<=6*SG);
        result+=p.prob*(total/cnt)/(1ll<<20);
    }
    return result;
}

// Exact Walsh checks on remaining groups, accelerated by flag orbits.
vector<int> flagweights(const Basis& b){
    array<U,Q> colors{};
    for(unsigned v:b.span){
        unsigned x=v&M,z=v>>Q;
        U h=pc(x)+17*pc(z)+289*pc(x&z);h*=h*0x94d049bb133111ebull+583;
        for(unsigned a=x|z;a;a&=a-1){
            int k=countr_zero(a);colors[k]+=h*((x>>k&1)+2*(z>>k&1));
        }
    }
    Rows p{};int budget=200;
    vector<int> ds(1<<Q);iota(ds.begin(),ds.end(),0);
    auto findroot=[&](int x){
        while(ds[x]!=x){ds[x]=ds[ds[x]];x=ds[x];}
        return x;
    };
    auto search=[&](auto&& self,int k,unsigned used)->void{
        if(budget<=0)return;
        if(k==Q){
            budget--;
            for(unsigned v:b.rows)if(!b.contains(permute(v&M,p)|(permute(v>>Q,p)<<Q)))return;
            for(int a=0;a<=M;a++){
                int r=findroot(a),s=findroot(permute(a,p));ds[max(r,s)]=min(r,s);
            }
            return;
        }
        for(int i=0;i<Q;i++)if(!(used>>i&1)&&colors[k]==colors[i]){
            p[k]=i;self(self,k+1,used|(1<<i));
        }
    };
    search(search,0,0);
    vector<int> freq(M+1);for(int a=0;a<=M;a++)freq[findroot(a)]++;
    return freq;
}
#include <immintrin.h>
struct alignas(32) Vec{int a[8];};
Vec table[Q+1][Q+1][Q+1][Q+1]{};
void read_table(int n){
    ifstream f("table"+to_string(n)+".txt");
    int scale=1<<(30-n);
    for(int y=0;y<=n;y+=2) for(int v=0;v<=n-y;v++)
      for(int x=0;x<=v;x++) for(int z=0;z<=v-x;z++){
        int a,b,c,d;f>>a>>b>>c>>d;check(f&&a==x&&b==y&&c==v&&d==z);
        for(int j=0;j<6;j++){
            int h=0;f>>h; check(f&&h<=scale&&h>=-scale);
            table[x][y][v][z].a[j]=h;
        }
      }
}
I evaluate(const Basis& b,I stop){
    const int N=1<<b.n;
    I sum=0;
    Vec coeff[1<<Q]; __m256i work[1<<Q];
    int mask[1<<Q];
    static thread_local vector<int> order;
    if(order.empty()){for(int f=0;f<N;f++)order.push_back(f);
        sort(order.begin(),order.end(),[](int a,int c){return pc(a)<pc(c);});}
    I remaining=6ll<<(30+2*b.n);
    auto freq=flagweights(b);
    for(int f:order){
        if(!freq[f])continue;
        // f marks the weak flags. Delete Pauli words vanishing there.
        unsigned piv[2*Q]{};
        for(int j=0;j<N;j++){
            unsigned a=b.span[j],X=a&M,Z=a>>Q;
            unsigned vx=X&~Z,vz=Z&~X;
            if(vx&~f){
                coeff[j]={};mask[j]=0;continue;
            }
            mask[j]=vx;
            Vec s=table[pc(vx)][yy(a)][pc(X^Z)][pc(vz&f)];
            for(int t=0;t<8;t++)coeff[j].a[t]=b.sg[j]*s.a[t];
            // Row-reduce vectors (j,vx) to prune sign flips that
            // only permute the Walsh outcomes.
            unsigned row=j|(vx<<Q);
            while(row){
                int l=countr_zero(row);
                if(!piv[l]){piv[l]=row;break;}
                row^=piv[l];
            }
        }
        unsigned visible=0;
        for(int j=0;j<b.n;j++) if(piv[j+Q])visible|=1u<<j;
        I subtotal=0;
        for(unsigned m=visible;;m=(m-1)&visible){
            for(int j=0;j<N;j++){
                int sg=(pc(m&mask[j])&1)?-1:1;
                work[j]=_mm256_sign_epi32(bit_cast<__m256i>(coeff[j]),_mm256_set1_epi32(sg));
            }
            for(int h=1;h<N;h*=2) for(int j=0;j<N;j+=2*h)
              for(int k=j;k<j+h;k++){
                __m256i u=work[k],v=work[k+h];
                work[k]=_mm256_add_epi32(u,v);work[k+h]=_mm256_sub_epi32(u,v);
              }
            __m256i acc=_mm256_setzero_si256();
            for(int j=0;j<N;j++){
                __m256i a=_mm256_abs_epi32(work[j]);
                acc=_mm256_add_epi64(acc,_mm256_cvtepi32_epi64(_mm256_castsi256_si128(a)));
                acc=_mm256_add_epi64(acc,_mm256_cvtepi32_epi64(_mm256_extracti128_si256(a,1)));
            }
            I tmp[4];_mm256_storeu_si256(reinterpret_cast<__m256i*>(tmp),acc);
            subtotal+=tmp[0]+tmp[1]+tmp[2]+tmp[3];
            if(!m)break;
        }
        sum+=freq[f]*subtotal<<(b.n-pc(visible));
        if(stop>0){
            remaining-=freq[f]*6ll<<(30+b.n);
            I denom=1ll<<(30+2*b.n);
            I correction=(6ll*46)<<(3*b.n);
            if(sum+remaining+correction<I(2874ull*denom/625ull))return 0;
        }
    }
    return sum;
}

// Four screening and verification stages.
Reps first(const Reps& g){
    vector<int> result(g.size());
    atomic<int> unresolved(0);
    parallel_loop(int(g.size()),[&](int j){
        Basis b(Q,g[j]);
        if(pass(conditioned(b,true)))return;
        int mask=singletons(b);
        unresolved++;
        if(mask&&pass(peeled(b,mask,true)))return;
        result[j]=1+pc(mask);
    });
    int counts[Q+1]{};Reps out;
    for(size_t j=0;j<g.size();j++)if(result[j]){
        counts[result[j]-1]++;out.push_back(g[j]);
    }
    cout<<"total="<<g.size()<<" unresolved="<<unresolved<<" after singletons="<<out.size()<<" time="<<clock()/double(CLOCKS_PER_SEC)<<endl;
    for(int v:counts)cout<<v<<" ";cout<<endl;
    return out;
}
Reps second(const Reps& g){
    vector<Rows> out;mutex mx;
    atomic<I> counts[Q+1]{},after[Q+1]{},fails[Q+1]{};
    parallel_loop(int(g.size()),[&](int j){
        Basis b(Q,g[j]);unsigned mask=0,fix=0;
        for(unsigned v:b.span){
            unsigned x=v&M,y=v>>Q;
            if(pc(x|y)==1){mask|=x|y;fix|=x;}
        }
        int l=pc(mask);
        Rows h=orient(g[j],fix);
        auto cases=orbits(h,mask);
        counts[l]+=cases.size();
        for(unsigned a:cases){
            auto r=orient(h,a);Basis c(Q,r);
            if(pass(conditioned(c,false)))continue;
            after[l]++;
            if(mask&&pass(peeled(c,mask,false)))continue;
            fails[l]++;
            lock_guard<mutex> lk(mx);out.push_back(r);
        }
        if(j%2000==0){lock_guard<mutex> lk(mx);cout<<"j="<<j<<" need="<<out.size()<<" time="<<clock()/double(CLOCKS_PER_SEC)<<endl;}
    });
    for(int l=0;l<=Q;l++)cout<<l<<" checked="<<counts[l]<<" unconfirmed="<<after[l]<<" direct="<<fails[l]<<endl;
    cout<<"still needed "<<out.size()<<" time="<<clock()/double(CLOCKS_PER_SEC)<<endl;
    return out;
}
Reps third(const Reps& g){
    vector<I> lb(g.size());
    parallel_loop(int(g.size()),[&](int i){
        Basis b(Q,g[i]);int m=singletons(b);
        lb[i]=kernel(b,m);
    });
    Reps out;int hist[Q+1]{};
    for(size_t i=0;i<g.size();i++)if(lb[i]*10000<=1168*12*SG){
        out.push_back(g[i]);hist[pc(singletons(Basis(Q,g[i])))]++;
    }
    for(int a:hist)cout<<a<<" ";cout<<endl;
    cout<<"gram remaining "<<out.size()<<" time="<<double(clock())/CLOCKS_PER_SEC<<endl;
    return out;
}
void fourth(const Reps& g){
    atomic<int> bad(0);
    parallel_loop(int(g.size()),[&](int i){
        I val=evaluate(Basis(Q,g[i],true),1);
        if(val){bad++;cout<<"failed "<<i<<" "<<val<<endl;}
        if(i%100==0)cout<<"count="<<i<<" time="<<clock()/double(CLOCKS_PER_SEC)<<endl;
    });
    check(bad==0);
    cout<<"q=11 fixed R1 > 1168/10000 passed on "<<g.size()<<" final bases time="<<clock()/double(CLOCKS_PER_SEC)<<endl;
}
int main()try{
    prepare();prepare_short();read_cuts();read_posterior();read_gram();read_soft();read_table(Q);
    Reps cover(1);
    for(int n=1;n<=Q;n++){
        cover=extend(n,cover);
        cout<<"q="<<n<<" retained="<<cover.size()<<" time="<<double(clock())/CLOCKS_PER_SEC<<endl;
    }
    auto after1=first(cover);
    Reps().swap(cover);
    auto after2=second(after1);
    auto after3=third(after2);
    fourth(after3);
}catch(const exception& e){cerr<<e.what()<<endl;return 2;}
