// Integral cohomology from independent graded matrices modulo 3^7.
// Saturated image of d(s-1) gives the kernel of d(s) by rational exactness.
#include <bits/stdc++.h>
#include <omp.h>
using namespace std;
using U=uint64_t;
struct Elem{int x,c;};
using Col=vector<Elem>;
using Mat=vector<Col>;
using Vec=vector<U>;
constexpr int pow3(int x){return x?3*pow3(x-1):1;}
#ifdef NDEBUG
#error assertions required
#endif
constexpr int PREC=7;
constexpr int P=pow3(PREC);
int inv(int a,int m){
    assert(a%3);int x=a%3;
    for(int i=0;i<4;i++)x=U(x)*(2+m-U(x)*a%m)%m;
    assert(U(x)*a%m==1);return x;
}
struct Raw{uint32_t i,j;U c;};
static_assert(CHAR_BIT==8 && endian::native==endian::little && sizeof(int)==4);
static_assert(sizeof(Raw)==16 && is_trivially_copyable_v<Raw>);
static_assert(offsetof(Raw,j)==4 && offsetof(Raw,c)==8);
void read_words(ifstream& f,int* dest,size_t n){
    vector<char> bytes(4*n);
    f.read(bytes.data(),bytes.size());
    assert(f);
    for(size_t i=0;i<n;i++)memcpy(dest+i,bytes.data()+4*i,4);
}
struct Space{
    vector<int> w,k,n;
    void load(ifstream&f){
        int sz=w.size();
        vector<int>x(sz);
        read_words(f,x.data(),x.size());
        if(n.size()) {assert(x==w);return;}
        w=move(x);n.resize(321);k.resize(sz);
        for(int i=0;i<sz;i++){
            int v=w[i];assert(v>=0&&v<=320&&v%4==0);k[i]=n[v]++;
        }
    }
};
string dir;
const vector<int> deg={0,4,12,28,36,60,76,84,108,108,172,228,112,232,256,272,280};
const vector<string> nm={"d","alpha1","beta1","beta2","beta33","beta4","beta5","beta63","beta7","beta99","beta11","beta153","beta98","beta152","beta188","beta184","beta182"};
vector<Space> spaces;
vector<Mat> readmatrix(int j,int s){
    ifstream file(dir+"/"+(j?"m"+to_string(j):"d")+"_"+to_string(s+1),ios::binary);
    if(!file)throw runtime_error("missing matrix "+to_string(j)+" "+to_string(s+1));
    int a[4];read_words(file,a,4);
    assert(file && a[2]==s+1 && a[3]==deg[j]);
    assert(a[0]>0 && a[0]<1000000 && a[1]>0 && a[1]<1000000);
    Space &u=spaces[s],&v=spaces[s+1];
    assert((!u.n.size() || int(u.w.size())==a[0]) && (!v.n.size() || int(v.w.size())==a[1]));
    u.w.resize(a[0]);v.w.resize(a[1]);u.load(file);v.load(file);
    vector<Mat> out(321);
    for(int t=0;t<=320;t++)out[t].resize(u.n[t]);
    vector<char> raw(8192*sizeof(Raw));
    while(file){
        file.read(raw.data(),raw.size());assert(file.gcount()%16==0);
        for(int k=0;k<file.gcount()/16;k++){
            Raw entry;
            memcpy(&entry,raw.data()+16*k,sizeof entry);
            auto [i,l,c]=entry;
            assert(u.w.at(i)+deg[j]==v.w.at(l)&& c>0 && c<(j>=2?3:P));
            out[u.w[i]][u.k[i]].push_back({v.k[l],int(c)});
        }
    }
    assert(file.eof() && !file.bad());return out;
}
Col reduce(const Vec &v,int mod){
    Col a;
    for(int i=0;i<(int)v.size();i++)if(auto c=v[i]%mod)a.push_back({i,int(c)});
    return a;
}
Col act(const Mat&m,const Col &x,int dim,int q){
    Vec v(dim);
    for(auto [i,b]:x)for(auto y:m[i])v[y.x]+=U(y.c)*b;
    return reduce(v,q);
}
struct Gen{int ord;Col z;};
struct Basis{
    int dim;
    vector<Gen> basis;
    vector<int> pivot;
    void rem(Vec &v,int md,Col *out=nullptr)const{
        int n=0;
        for(int k=0;k<(int)basis.size();k++){
            int c=v[pivot[k]]%md;
            int ord=basis[k].ord;
            if(ord>1){
                assert(!out || md>=ord);
                if(out && c%ord)out->push_back({n,c%ord});
                n++;
            }
            if(c)for(auto [i,a]:basis[k].z)v[i]+=U(md-c)*a;
        }
    }
    void build(const Mat &m,int d){
        dim=d;
        Mat a;
        for(auto &z:m)if(z.size())a.push_back(z);
        for(int ord=1;!a.empty();ord*=3){
            assert(ord<P);
            int md=P/ord;
            stable_sort(a.begin(),a.end(),[](const auto&x,const auto&y){return x.size()<y.size();});
            Mat b;
            for(auto &z:a){
                Vec v(d);for(auto e:z){assert(!v[e.x]);v[e.x]=e.c;}
                rem(v,md);Col y=reduce(v,md);
                if(!y.size())continue;
                auto pos=find_if(y.begin(),y.end(),[](const auto&x){return x.c%3;});
                if(pos==y.end()){
                    for(auto &w:y)w.c/=3;
                    b.push_back(move(y));
                }else{
                    pivot.push_back(pos->x);int c=inv(pos->c,md);
                    for(auto &e:y)e.c=U(e.c)*c%md;
                    basis.push_back({ord,move(y)});
                }
            }
            a=move(b);
        }
    }
    Col coords(const Col &x,int md)const{
        // Each vector of order r is known modulo P/r. Keep the common precision.
        for(auto &g:basis)md=min(md,P/g.ord);
        Vec v(dim);
        for(auto e:x)v[e.x]=e.c;
        Col y;rem(v,md,&y);
        for(U a:v)assert(a%md==0);
        return y;
    }
};
struct Grp{
    vector<Gen> g;
    int rank=0;
};
void buildall(int top,int L,int count){
    vector<vector<Grp>> G(L+1, vector<Grp>(321));
    G[0][0].g.push_back({1,{{0,1}}});
    ofstream records(dir+"/coh.dat");records<<"G 0 0 0 1\n";
    double t0=omp_get_wtime();
    vector<Basis> prev;
    for(int r=1;r<=L;r++){
        auto dy=readmatrix(0,r-1);vector<Basis> curr(321);
        #pragma omp parallel for schedule(dynamic)
        for(int t=top;t>=0;t-=4){
            auto &B=curr[t];
            int d=spaces[r].n[t];B.build(dy[t],d);
            G[r][t].rank=int(B.basis.size());
            assert(G[r][t].rank+G[r-1][t].rank==spaces[r-1].n[t]-int(t==0&&r==1));
            if(r>1)for(auto &g:prev[t].basis)
                assert(act(dy[t],g.z,d,P/g.ord).empty());
            for(auto &g:B.basis)if(g.ord>1)G[r][t].g.push_back(g);
        }
        if(r==L)break;
        for(int t=0;t<=top;t+=4){
            auto &gs=G[r][t].g;
            for(int i=0;i<(int)gs.size();i++)records<<"G "<<t<<" "<<r<<" "<<i<<" "<<gs[i].ord<<"\n";
        }
        for(int j=1;j<=count;j++){
            int s=r-(j==1?1:2);
            if(s<0)continue;
            auto mul=readmatrix(j,s);
            for(int t=0;t+deg[j]<=top;t+=4){
                int h=t+deg[j];
                auto &in=G[s][t].g;
                for(int i=0;i<(int)in.size();i++){
                    auto &g=in[i];int q=P/g.ord;
                    Col w=act(mul[t],g.z,spaces[s+1].n[h],j==1?q:3);
                    if(j!=1){
                        w=act(dy[h],w,spaces[r].n[h],P);
                        q=P/3;
                        for(auto &e:w){assert(e.c%3==0);e.c/=3;}
                    }
                    Col z=curr[h].coords(w,q);
                    for(auto [k,c]:z)assert((3*c)%G[r][h].g.at(k).ord==0);
                    records<<nm[j]<<" "<<t<<" "<<s<<" "<<i<<" "<<h<<" "<<r;
                    for(auto [k,c]:z)records<<" "<<k<<" "<<c;
                    records<<"\n";
                }
            }
        }
        prev=move(curr);records.flush();assert(records);
        cerr<<r<<" sec "<<omp_get_wtime()-t0<<"\n";
    }
    records<<"ok\n";records.close();assert(records);
}
int main(int argc,char**argv){
    static_assert(sizeof(int)==4 && sizeof(Raw)==16);
    assert(argc==3);dir=argv[1];int L=27;spaces.resize(L+1);
    int nth=stoi(argv[2]);assert(nth>=1 && nth<=16);omp_set_num_threads(nth);
    buildall(304,L,nm.size()-1);
}
