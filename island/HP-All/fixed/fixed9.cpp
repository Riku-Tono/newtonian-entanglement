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
constexpr int Q=9, M=(1<<Q)-1;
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
    Basis(int q,const Rows& g):rows(g),n(q){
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
                sg[j+(1<<i)]=sg[j]*phase(span[j],a);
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
        U h=mix(pc(x)+17*pc(z)+289*pc(x&z));
        Color c{};
        for(int k=0;k<Q;k++){
            int t=((x>>k)&1)+2*((z>>k)&1);
            c[k]=t?static_cast<unsigned char>(h>>(8*t)):0;
        }
        lookup[a]=bit_cast<__m128i>(c);
    }
}
struct Entry{Rows g;Color c;U key;};
bool equivalent(int n,const Entry& a,const Entry& b){
    unsigned piv[2*Q]{};
    for(int j=0;j<n;j++){
        unsigned v=b.g[j];
        while(v){
            int k=countr_zero(v);
            if(!piv[k]){piv[k]=v;break;}
            v^=piv[k];
        }
    }
    Rows p{};
    auto test=[&](auto&& self,int i,unsigned used)->bool{
        if(i==n){
            for(int j=0;j<n;j++){
                unsigned v=a.g[j],w=0;
                for(int k=0;k<n;k++) w|=((v>>k)&((1<<Q)|1))<<p[k];
                while(w){
                    unsigned row=piv[countr_zero(w)];
                    if(!row)return false;
                    w^=row;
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
void children(int n,const Reps& prev,size_t lo,size_t hi,vector<Entry>& out){
    unsigned x=1u<<(n-1),z=x<<Q;
    for(size_t s=lo;s<hi;s++){
        Rows g=prev[s];Basis b(n-1,g);
        unsigned reps[1<<Q]{};
        unsigned len=1;
        for(int j=0;j<2*Q;j++)if(j%Q<n-1&&!b.piv[j]){
            for(unsigned i=0;i<len;i++)reps[i+len]=reps[i]|(1<<j);
            len*=2;
        }
        check(len==x);
        auto add=[&](const __m128i& c,unsigned t,unsigned w){
            Color col=bit_cast<Color>(c);
            U key=0;
            for(int i=0;i<n;i++){
                if(col[i]<col[n-1])return;
                key+=mix(col[i]);
            }
            Rows r=g;r[n-1]=t;
            for(int i=0;i<n-1;i++)if(sym(w,g[i]))r[i]|=z;
            out.push_back({r,col,key});
        };
        __m128i c=_mm_setzero_si128();
        for(unsigned i=0;i<x;i++) c=_mm_add_epi8(c,_mm_add_epi8(lookup[b.span[i]],lookup[b.span[i]|z]));
        add(c,z,0);
        for(unsigned j=0;j<x;j++){
            unsigned w=reps[j],t=w|x|(yy(w)%2?z:0);
            __m128i acc=_mm_setzero_si128();
            for(unsigned i=0;i<x;i++){
                unsigned h=b.span[i];
                unsigned v=h | (unsigned(sym(w,h))<<(Q+n-1));
                acc=_mm_add_epi8(acc,_mm_add_epi8(lookup[v],lookup[v^t]));
            }
            add(acc,t,w);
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
        for(size_t i=l;i<r;i++){
            bool dup=false;
            for(size_t k=l;k<i;k++)if(equivalent(n,a[k],a[i])){dup=true;break;}
            if(!dup)out.push_back(a[i].g);
        }
        l=r;
    }
    return out;
}
#include <cmath>
constexpr int NC=182, V=184;
constexpr I Scale=1<<15, S2=Scale*Scale;
struct alignas(32) Raw{int a[V]{};};
struct alignas(32) Weight{I a[V]{};};
Raw mass[5],squared[5][5][10][10];
int label[NC];
void read_cuts(){
    int k=0;for(int t=0;t<6;t++)for(int i=0;i<=t;i++)for(int j=t+1;j<13;j++)label[k++]=t;
    check(k==NC);
    ifstream f("conditional.txt");
    auto read=[&](Raw& r){for(int i=0;i<NC;i++){f>>r.a[i];check(f&&r.a[i]>=-S2&&r.a[i]<=S2);}};
    for(int y=0;y<5;y++)read(mass[y]);
    for(int y=0;y<5;y++)for(int z=y;z<5;z++)for(int v=0;v<10-2*z;v++)for(int x=0;x<=v;x++)read(squared[y][z][v][x]);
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
I conditioned(const Basis& b){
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
    check(cnt<=256);
    vector<Weight> sums(cnt),av(cnt);
    int counts[5][5][10][10]{};
    for(unsigned h=0;h<cnt;h++){
        unsigned r=yword[h];
        add(av[h],mass[pc(r)/2],1);
        for(int j=0;j<=M;j++)if((D[j]&r)==0){
            int a=pc(Y[j])/2,c=pc(Y[j]^r)/2,v=pc(D[j]);
            counts[min(a,c)][max(a,c)][v][X[j]]++;
        }
        for(int y=0;y<5;y++)for(int z=y;z<5;z++)for(int v=0;v<10-2*z;v++)for(int x=0;x<=v;x++)
            if(int c=counts[y][z][v][x]){add(sums[h],squared[y][z][v][x],c);counts[y][z][v][x]=0;}
    }
    fwt(sums.data(),cnt);fwt(av.data(),cnt);
    I total=0;
    for(unsigned i=0;i<cnt;i++){
        I best[6]{};
        for(int k=0;k<NC;k++){
            I arg=sums[i].a[k]+I(cnt)*(M+1);
            check(arg>=0&&arg<(1ll<<49));
            I rt=I(sqrt(double(arg)));check(rt>=0&&rt<1ll<<30);
            if(rt*rt<arg)++rt;check(rt*rt>=arg);
            int t=label[k];best[t]=max(best[t],av[i].a[k]-cnt-rt*Scale);
        }
        total+=accumulate(best,best+6,0ll);
    }
    return total/cnt;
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
    for(int f:order){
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
        sum+=subtotal<<(b.n-pc(visible));
        if(stop>0){
            remaining-=6ll<<(30+b.n);
            I denom=1ll<<(30+2*b.n);
            I correction=(6ll*23)<<(3*b.n);
            if((sum+remaining+correction)*2500<(15000-12*stop)*denom)return 0;
        }
    }
    return sum;
}
int main()try{
    prepare();read_cuts();read_table(Q);
    Reps g(1);
    for(int n=1;n<=Q;n++){
        g=extend(n,g);
        cout<<"q="<<n<<" reps="<<g.size()<<" time="<<clock()/double(CLOCKS_PER_SEC)<<endl;
    }
    check(g.size()==1543074);
    vector<int> todo;
    mutex mx;atomic<int> next(0);
    auto prune=[&](){
        for(;;){
            int lo=next.fetch_add(64);
            if(lo>=int(g.size()))break;
            for(int j=lo;j<min(lo+64,int(g.size()));j++){
                I lower=conditioned(Basis(Q,g[j]));
                if(lower*2500<=316*12ll*S2){
                    lock_guard<mutex> lk(mx);todo.push_back(j);
                }
            }
        }
    };
    thread th(prune);prune();th.join();
    cout<<"after conditioning: "<<todo.size()<<" time="<<clock()/double(CLOCKS_PER_SEC)<<endl;
    next=0;atomic<int> failures(0);
    auto work=[&](){
        for(;;){
            int z=next.fetch_add(1);
            if(z>=int(todo.size()))break;
            int j=todo[z]; I total=evaluate(Basis(Q,g[j]),316);
            if(total){failures++;lock_guard<mutex> lk(mx);cout<<"unresolved "<<j<<" "<<total<<endl;}
            if(z%2000==0){lock_guard<mutex> lk(mx);cout<<"count="<<z<<" time="<<clock()/double(CLOCKS_PER_SEC)<<endl;}
        }
    };
    thread th2(work);work();th2.join();
    check(failures==0);
    cout<<"verified q=9 fixed R1 > 316/2500 time="<<clock()/double(CLOCKS_PER_SEC)<<endl;
}catch(const exception& e){cerr<<e.what()<<endl;return 2;}
