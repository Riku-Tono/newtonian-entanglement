// Generator from HP-All/fixed/fixed9.cpp. Adaptive lower-bound certificate. C++20. Binary word x | (z << Q).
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

constexpr int N=512;
template<int H> inline void fw(__m256i *p){
    if constexpr(H>1){
       fw<H/2>(p);fw<H/2>(p+H/2);
       for(int i=0;i<H/2;i++){auto a=p[i],b=p[i+H/2];p[i]=_mm256_add_epi32(a,b);p[i+H/2]=_mm256_sub_epi32(a,b);}
    }
}
void scan(int count,const Rows *G,const unsigned short *T,const int *A,int first,int size,int *out){
  alignas(32) __m256i W[N],coeff[4096];
  for(int j=0;j<2048;j++){
      coeff[j]=_mm256_loadu_si256((const __m256i*)(A+8*j));
      coeff[2048+j]=_mm256_sub_epi32(_mm256_setzero_si256(),coeff[j]);
  }
  for(int start=first;start<first+size;start+=128){
    int num=min(first+size-start,128);
    unsigned U[128*N],S[128*N];
    for(int i=0;i<num;i++){
       Basis b(Q,G[start+i]);
       for(int j=0;j<N;j++){U[i*N+j]=b.span[j];S[i*N+j]=unsigned(b.sg[j]<0)<<11;}
    }
    for(int k=0;k<count;k++){
      auto *t=T+(k<<18);
      for(int i=0;i<num;i++){
        for(int j=0;j<N;j++)W[j]=coeff[t[U[i*N+j]]+S[i*N+j]];
        fw<8>(W);
        for(int j=8;j<N;j+=8)fw<8>(W+j);
        for(int h=8;h<N;h*=2)for(int b=0;b<N;b+=2*h)for(int j=b;j<b+h;j++){
            auto x=W[j],y=W[j+h];W[j]=_mm256_add_epi32(x,y);W[j+h]=_mm256_sub_epi32(x,y);
        }
        auto acc=W[0];
        for(int j=1;j<N;j++)acc=_mm256_min_epi32(acc,W[j]);
        acc=_mm256_min_epi32(acc,_mm256_permute2x128_si256(acc,acc,1));
        acc=_mm256_min_epi32(acc,_mm256_shuffle_epi32(acc,0x4e));
        acc=_mm256_min_epi32(acc,_mm256_shuffle_epi32(acc,0xb1));
        out[(start+i)*count+k]=_mm256_extract_epi32(acc,0);
      }
    }
  }
}

int main(int argc,char**argv) try{
    check(argc==3);int first=stoi(argv[1]),last=stoi(argv[2]);
    check(first>=0&&first<=last&&last<=2);
    prepare();Reps rep(1);
    for(int i=1;i<=Q;i++)rep=extend(i,rep);
    check(rep.size()==1543074);
    const int sizes[]={1,9,36};
    for(int k=first;k<=last;k++){
        ifstream f("tab"+to_string(k)+".bin",ios::binary);
        int count=sizes[k];
        vector<unsigned short>T((1<<18)*count);
        vector<int>A(2048*8);
        f.read((char*)T.data(),T.size()*2);
        f.read((char*)A.data(),A.size()*4);
        check(f.good());check(f.peek()==EOF);
        for(auto t:T)check(t<2048);
        for(auto v:A)check(abs((long long)v)*N<(1ll<<31));
        vector<int> score(rep.size()*count);
        int mid=k==2?int(rep.size()/2):0;
        auto left=[&](){scan(count,rep.data(),T.data(),A.data(),0,mid,score.data());};
        thread th(left);
        scan(count,rep.data(),T.data(),A.data(),mid,int(rep.size())-mid,score.data());
        th.join();
        cout<<"minimum "<<k<<" "<<*min_element(score.begin(),score.end())<<endl;
    }
}
catch(exception const& e){cerr<<e.what()<<endl;return 2;}
