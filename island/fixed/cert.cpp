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
constexpr int Q=10, M=(1<<Q)-1;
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
struct Colors{
    U h[Q]{};
    // Equal colors are never used as proof of equivalence.
    Colors(const Basis& b){
        for(int i=1;i<(1<<b.n);i++){
            unsigned a=b.span[i],x=a&M,z=a>>Q;
            U code=pc(x)+17*pc(z)+289*pc(x&z);
            U mix=code*0x9e3779b97f4a7c15ull;
            mix=(mix^(mix>>30))*0xbf58476d1ce4e5b9ull;
            for(unsigned bits=x|z;bits;bits&=bits-1){
                int j=countr_zero(bits);
                h[j]+=mix*(1+((x>>j)&1)+2*((z>>j)&1));
            }
        }
    }
    U key(int n)const{U k=0; for(int i=0;i<n;i++)k+=h[i]*h[i]+(h[i]>>4);return k;}
};
struct Entry{Rows g; Colors c;};
bool equivalent(const Basis& a,const Colors& c,const Entry& b){
    const Basis t(a.n,b.g);
    Rows p{};
    auto test=[&](auto&& self,int i,unsigned used)->bool{
        if(i==a.n){
            for(int j=0;j<a.n;j++){
                unsigned v=a.rows[j],w=0;
                for(int k=0;k<a.n;k++) w|=((v>>k)&((1<<Q)|1))<<p[k];
                if(!t.contains(w))return false;
            }
            return true;
        }
        for(int k=0;k<a.n;k++)if(c.h[i]==b.c.h[k]&&!(used>>k&1)){
            p[i]=k;
            if(self(self,i+1,used|(1<<k)))return true;
        }
        return false;
    };
    return test(test,0,0);
}
using Reps=vector<Rows>;
Reps extend(int n,const Reps& prev){
    unordered_map<U,vector<Entry>> seen;
    Reps rep;
    auto add=[&](const Rows& g){
        Basis a(n,g); Colors c(a);
        auto& bucket=seen[c.key(n)];
        for(auto& b:bucket)if(equivalent(a,c,b))return;
        bucket.push_back(Entry{g,c});rep.push_back(g);
    };
    unsigned x=1<<(n-1),z=x<<Q;
    for(auto g:prev){
        g[n-1]=z;add(g);
        Basis base(n-1,g);
        vector<unsigned> reps={0};
        for(int i=0;i<2*Q;i++) if(i%Q<n-1&&!base.piv[i]){
            int len=int(reps.size());
            for(int j=0;j<len;j++)reps.push_back(reps[j]|(1<<i));
        }
        check(reps.size()==x);
        for(auto w:reps){
            Rows r{};
            for(int j=0;j<n-1;j++)r[j]=g[j]^(sym(w,g[j])?z:0);
            r[n-1]=w|x|(yy(w)%2?z:0);
            add(r);
        }
    }
    return rep;
}
#include <cmath>
constexpr I T=1<<20;
constexpr int J=78;
struct Cauchy{
    I val[J][6]{};
} cuts[Q+1][Q+1][Q+1];
I mass[J];
void read_clip(int n){
    ifstream f("clip"+to_string(n)+".txt");
    for(int i=0;i<J;i++){
      f>>mass[i];check(f&&mass[i]>=0&&mass[i]<=T);
      for(int y=0;y<=n;y+=2)for(int v=0;v<=n-y;v++)for(int x=0;x<=v;x++){
        for(I& k:cuts[x][y][v].val[i]){f>>k;check(f&&k>=0&&k<=T*T);}
      }
    }
}
I clip_bound(const Basis& b){
    Cauchy out{};
    for(int j=0;j<(1<<b.n);j++){
        unsigned a=b.span[j],x=a&M,z=a>>Q;
        auto& d=cuts[pc(x&~z)][yy(a)][pc(x^z)];
        for(int i=0;i<J;i++)for(int t=0;t<6;t++)out.val[i][t]+=d.val[i][t];
    }
    I best[6]{};
    for(int i=0;i<J;i++)for(int t=0;t<6;t++){
        I v=out.val[i][t];
        I rt=I(sqrt(double(v)));check(rt>=0&&rt<1ll<<30);
        if(rt*rt<v)++rt; check(rt*rt>=v);
        best[t]=max(best[t],mass[i]-rt);
    }
    return accumulate(best,best+6,0ll);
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
    static vector<int> order;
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
            I correction=6ll<<(4*b.n);
            if((sum+remaining+correction)*4000<(24000-12*stop)*denom)return 0;
        }
    }
    return sum;
}
int main(int argc,char** argv) try {
    check(argc==2);int n=stoi(argv[1]);check(n>=6&&n<=8);
    Reps r(1);
    for(int i=1;i<=n;i++){
        r=extend(i,r);
        cout<<"q="<<i<<" reps="<<r.size()<<" time="<<double(clock())/CLOCKS_PER_SEC<<endl;
    }
    read_table(n);if(n==8)read_clip(n);
    I stop=n==8?529:0;int kept=0;
    I worst=0;int count=0;
    for(auto& g:r){
        Basis b(n,g);
        count++;
        if(stop&&clip_bound(b)*4000>stop*12*T)continue;
        kept++;
        I total=evaluate(b,stop);
        if(stop&&total){
            cout<<"exception at "<<count<<endl;check(false);
        }
        if(total>worst){
            worst=total;
            cout<<"record "<<count<<" sum "<<worst<<" L "<<.5-double(worst)/12/(1ll<<(30+2*n))-(1<<n)/2./(1<<(30-n))<<endl;
        }
        if(kept%5000==0)cout<<"count="<<count<<" time="<<double(clock())/CLOCKS_PER_SEC<<endl;
    }
    check((n==6&&worst==18484890394560ll&&count==875)||(n==7&&worst==76017718644864ll&&count==6280)||(n==8&&count==73124&&kept==33088));
    cout<<"done q="<<n<<" kept="<<kept<<" sum="<<worst<<" time="<<double(clock())/CLOCKS_PER_SEC<<endl;
}
 catch (const exception& e){cerr<<e.what()<<endl; return 2;}
