// Integer verifier for the four-angle comparison. C++20, x86-64.
// Reads prepare.py's little-endian signed 64-bit files in the current directory.
// /arch:AVX2 or -mavx2 enables a vectorized integer dot product.
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <array>
#include <algorithm>
#include <chrono>
#if defined(__AVX2__)
#include <immintrin.h>
#endif
using i64=std::int64_t;
constexpr int N=430,n=91,U=145,D=92;
constexpr i64 T=1LL<<20, S=T*T, B=1LL<<30;
constexpr i64 sqrt_half=777472127993LL; // floor(S/sqrt(2))
static_assert(sizeof(i64)==8);
struct Z { i64 x,y; };
static_assert(sizeof(Z)==16);
Z conjz(Z a){return {a.x,-a.y};}
Z operator+(Z a,Z b){return {a.x+b.x,a.y+b.y};}
Z operator-(Z a,Z b){return {a.x-b.x,a.y-b.y};}
Z times(Z a,i64 x){return {a.x*x,a.y*x};}
Z times(Z a,Z b){return {a.x*b.x-a.y*b.y,a.x*b.y+a.y*b.x};}
i64 norm2(Z a){return a.x*a.x+a.y*a.y;}
bool small(Z a,i64 b){return -b<=a.x&&a.x<=b&&-b<=a.y&&a.y<=b;}
[[noreturn]] void die(int line){std::fprintf(stderr,"check failed at line %d\n",line);std::exit(1);}
#define require(x) do {if(!(x)) die(__LINE__);}while(0)

FILE* open_bin(const char* name){auto f=std::fopen(name,"rb");require(f);return f;}
template<class A> void read_obj(FILE *f,A &v){require(std::fread(&v,sizeof(v),1,f)==1);}
void close_bin(FILE *f){require(std::fgetc(f)==EOF&&!std::ferror(f));std::fclose(f);}

// Fixed-point multiply-accumulate with three limbs, denominator S.
// Result underestimates the scaled dot product by < 2.
struct Acc {
    i64 a=0,b=0,c=0;
    void add(i64 x,i64 y){
        const i64 h=x>>20,l=x&(T-1),k=y>>20,m=y&(T-1);
        a+=h*k; b+=h*m+l*k; c+=l*m;
    }
    i64 get()const{return a+(b>>20)+(c>>40);}
};
i64 mul(i64 x,i64 y){Acc z;z.add(x,y);return z.get();}
Z quarter(Z z,int q){
    switch(q&3){
        case 0:return z;
        case 1:return {-z.y,z.x};
        case 2:return {-z.x,-z.y};
        default:return {z.y,-z.x};
    }
}
Z turn(Z z,int j){ // j odd
    auto t=quarter(z,(j&7)/2);
    return {mul(t.x-t.y,sqrt_half),mul(t.x+t.y,sqrt_half)};
}
i64 G[U+1][n][n];
void galerkin(){
    FILE *file=open_bin("galerkin.bin");
    static i64 z[n],A[N][N],C[n][N];
    read_obj(file,z);
    for(auto v:z) require(0<v&&v<=5*S);
    i64 worst=0;
    for(int l=0;l<=U;l++){
        read_obj(file,A);read_obj(file,C);
        for(auto &r:A) for(auto x:r) require(-128*S<=x&&x<=128*S);
        for(auto &r:C) for(auto x:r) require(-32*S<=x&&x<=32*S);
        for(int i=0;i<N;i++) for(int j=0;j<n;j++){
            Acc s;for(int k=0;k<N;k++) s.add(A[i][k],C[j][k]);
            i64 err=s.get()-(i==j?z[j]:0);
            require(-128<=err&&err<=128);
            worst=std::max(worst,std::abs(err));
        }
        for(int i=0;i<n;i++)for(int j=0;j<=i;j++){
            i64 x=(mul(z[i],C[j][i])+mul(z[j],C[i][j]))/2;
            require(-2*S<=x&&x<=2*S);
            G[l][i][j]=G[l][j][i]=x;
        }
    }
    close_bin(file);
    std::printf("Galerkin 146 labels  worst scaled residual %lld / 2^40\n",(long long)worst);
}
struct Label {
    int x,y;
    i64 a,p;
    Z u[n];
    Z elem(int i,int j)const{
        auto z=Z{G[x][i][j],0}+quarter({G[y][i][j],0},i-j);
        return {z.x/2,z.y/2};
    }
};
struct Matrix {Z h[n][n];};
struct Row {
    alignas(32) i64 x[D],y[D];
};
Z scalar(const Row &r,const Row &s,int j){
#if defined(__AVX2__)
    __m256i x=_mm256_setzero_si256(),y=x;
    for(int k=0;k<j;k+=4){
        auto a=_mm256_load_si256((const __m256i*)&r.x[k]);
        auto b=_mm256_load_si256((const __m256i*)&r.y[k]);
        auto c=_mm256_load_si256((const __m256i*)&s.x[k]);
        auto d=_mm256_load_si256((const __m256i*)&s.y[k]);
        x=_mm256_add_epi64(x,_mm256_add_epi64(_mm256_mul_epi32(a,c),_mm256_mul_epi32(b,d)));
        y=_mm256_add_epi64(y,_mm256_sub_epi64(_mm256_mul_epi32(b,c),_mm256_mul_epi32(a,d)));
    }
    alignas(32) i64 rx[4],ry[4];
    _mm256_store_si256((__m256i*)rx,x);_mm256_store_si256((__m256i*)ry,y);
    return {rx[0]+rx[1]+rx[2]+rx[3],ry[0]+ry[1]+ry[2]+ry[3]};
#else
    Z z{};
    for(int k=0;k<j;k++){
        z.x+=r.x[k]*s.x[k]+r.y[k]*s.y[k];
        z.y+=r.y[k]*s.x[k]-r.x[k]*s.y[k];
    }
    return z;
#endif
}
i64 isqrt(i64 v){
    require(0<v&&v<=B*B);
    // Pure integer square root by Newton iteration.
    i64 t=B;
    for(;;){
        i64 u=(t+v/t)/2;
        if(u>=t)break;
        t=u;
    }
    require(t*t<=v&&(t+1)*(t+1)>v);
    return t;
}
// H/S Hermitian, read lower triangle only. Dyadic row scaling and
// an integer Gram certificate produce an exact positive definite witness.
bool positive(const Matrix &H){
    alignas(32) Row R[n]{};
    int shift[n];
    for(int i=0;i<n;i++){
        i64 diag=H.h[i][i].x;
        require(H.h[i][i].y==0&&diag>0&&diag<16384*S);
        int u=0;while(diag>S*(1LL<<(2*u)))u++;
        shift[i]=u;
        i64 d=diag*(1LL<<(20-2*u))-256*B;
        if(d<=0)return false;
        for(int j=0;j<i;j++){
            Z w=H.h[i][j];
            require(small(w,S*(1LL<<(u+shift[j]))));
            Z h=times(w,1LL<<(20-u-shift[j]));
            Z r=h-scalar(R[i],R[j],j);
            i64 p=R[j].x[j];Z l={r.x/p,r.y/p};
            if(!small(l,B))return false;
            d-=norm2(l);if(d<=0)return false;
            R[i].x[j]=l.x;R[i].y[j]=l.y;
        }
        R[i].x[i]=isqrt(d);
    }
    return true;
}
constexpr int count=(U+1)*(U+2)/2;
i64 bound_max=0;
std::vector<Label> labels;
void bounds(){
    FILE *file=open_bin("rank.bin");
    static Matrix h;
    labels.reserve(count);
    for(int x=0;x<=U;x++)for(int y=0;y<=x;y++){
        Label g;g.x=x;g.y=y;
        read_obj(file,g.a);read_obj(file,g.p);read_obj(file,g.u);
        require(0<g.a&&g.a<=g.p&&g.p<11*T/10);
        i64 norm=0;
        for(auto u:g.u){require(small(u,T));norm+=norm2(u);}
        require(norm<=S);
        for(int i=0;i<n;i++)for(int j=0;j<=i;j++){
            Z z=times(times(g.u[i],conjz(g.u[j])),g.p-g.a);
            h.h[i][j]=Z{z.x/T,z.y/T}-g.elem(i,j);
            if(i==j) h.h[i][i].x+=g.a*T-2*T;
        }
        require(positive(h));
        bound_max=std::max(bound_max,g.p);
        labels.push_back(g);
    }
    close_bin(file);
    std::printf("All %d rank-one upper bounds passed, max p = %lld / 2^20\n",
                count,(long long)bound_max);
}
struct Rotated { int index,sign,j; Z u[n]; };
bool simple(const Label &l,const Rotated &r){
    const Label &m=labels[r.index];
    if(l.p*m.p<=S)return true;
    i64 x=S-l.p*m.a,y=S-l.a*m.p;
    if(x<=0||y<=0)return false;
    Z dot{};
    for(int k=0;k<n;k++)dot=dot+times(l.u[k],conjz(r.u[k]));
    i64 xx=std::abs(dot.x)/T+36, yy=std::abs(dot.y)/T+36;
    i64 upper=(xx*xx+yy*yy+T-1)/T;
    return (x/T)*(y/T)*T >= (l.p-l.a)*(m.p-m.a)*upper;
}
void inverse(const Matrix &W,const Label &g){
    static Matrix h;
    constexpr i64 shift=5497558; // nearest integer to 5e-6 S
    for(int i=0;i<n;i++)for(int j=0;j<n;j++){
        require(small(W.h[i][j],4096*S));
        h.h[i][j]=g.elem(i,j);
        if(i==j)h.h[i][j].x+=shift;
        require(small(h.h[i][j],3*S));
    }
    for(int i=0;i<n;i++)for(int j=0;j<n;j++){
        Z o=conjz(W.h[j][i]);
        require(W.h[i][j].x==o.x&&W.h[i][j].y==o.y);
        Acc x,y;
        for(int k=0;k<n;k++){
            Z a=h.h[i][k],b=conjz(W.h[j][k]);
            x.add(a.x,b.x);x.add(-a.y,b.y);
            y.add(a.y,b.x);y.add(a.x,b.y);
        }
        require(small({x.get()-(i==j?S:0),y.get()},10000));
    }
}
bool direct(const Matrix &W,const Rotated &r){
    static Matrix H;
    auto &g=labels[r.index];
    for(int i=0;i<n;i++)for(int j=0;j<=i;j++){
        Z z=g.elem(i,j);
        if(r.sign==-1)z=conjz(z);
        if((i-j)&1)z=turn(z,r.j*(i-j));
        else z=quarter(z,r.j*(i-j)/2);
        H.h[i][j]=W.h[i][j]-z;
        if(i==j)H.h[i][j].x-=3*T;
    }
    return positive(H);
}
using clk=std::chrono::steady_clock;
static auto start=clk::now();
long long elapsed(){return std::chrono::duration_cast<std::chrono::seconds>(clk::now()-start).count();}
void pairs(){
    static Matrix W;
    FILE *file=open_bin("inverse.bin");
    std::vector<Rotated> v;
    v.reserve(8*count);
    i64 screened=0,full=0;
    for(int k=0;k<count;k++){
        read_obj(file,W);
        const auto &g=labels[k];
        if(g.p*bound_max<=S)continue;
        for(int s:{1,-1})for(int j:{1,3,5,7}){
            Rotated r;r.index=k;r.sign=s;r.j=j;
            for(int i=0;i<n;i++){
                Z z=g.u[i];z.y*=s;
                if(i&1){
                    z=quarter(z,((i*j)&7)/2);
                    constexpr i64 a=741455; // floor(T/sqrt(2))
                    z={(z.x-z.y)*a/T,(z.x+z.y)*a/T};
                }else z=quarter(z,j*i/2);
                r.u[i]=z;
            }
            v.push_back(r);
        }
        bool ready=false;
        for(auto &r:v){
            if(simple(g,r)){screened++;continue;}
            if(!ready){inverse(W,g);ready=true;}
            if(!direct(W,r)){
                std::fprintf(stderr,"failed: %d %d  %d %d  %d %d\n",g.x,g.y,labels[r.index].x,labels[r.index].y,r.sign,r.j);
                die(__LINE__);
            }
            full++;
            if(full%10000==0)std::printf("%lld direct checks, %lld s\n",(long long)full,elapsed());
        }
    }
    close_bin(file);
    const i64 h=i64(v.size())/8;
    require(full+screened==4*h*(h+1));
    std::printf("%lld retained, %lld rank tests, %lld direct, %lld s. PASSED\n",
        (long long)h,(long long)screened,(long long)full,elapsed());
}
int main(){
    std::setvbuf(stdout,nullptr,_IONBF,0);
    static_assert(sizeof(Matrix)==2*n*n*sizeof(i64));
    galerkin();std::printf("first phase %lld s\n",elapsed());
    bounds();std::printf("second phase %lld s\n",elapsed());
    pairs();
}
