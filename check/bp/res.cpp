// Independent minimal BP resolution for the sphere at 3.
// All internal degrees divided by 4. Arithmetic is exact modulo 3^PREC.
#include <bits/stdc++.h>
#include <omp.h>
using namespace std;
using u32=uint32_t; using u64=uint64_t;
#ifdef NDEBUG
#error assertions required
#endif
constexpr int PREC=7;
constexpr int pow3(int a){return a?3*pow3(a-1):1;}
constexpr int P=pow3(PREC);
static_assert(PREC>=2 && PREC<=9);
constexpr int B=17,M=1<<B, mask=M-1,N=81;
int top,L; double start;
double elapsed(){return omp_get_wtime()-start;}
const int bits[]={0,7,12,15};
int weight(int x){return (x&127)+4*((x>>7)&31)+13*((x>>12)&7)+40*((x>>15)&3);}
struct Trm{uint16_t v,t,u,c;};
struct Cell{uint16_t v,t,c;};
struct Pair{int id,c;};
struct Term{int col;uint16_t m,c;};
using Row=vector<Term>;
using Small=vector<Pair>;
using Poly=vector<Trm>;
int enc[4096],wt[4096],ix[M],low[N+1],rel[4096],num;
int shift2[N][4096],shift3[N][4096],cnt2[N],cnt3[N];
vector<Poly> law;
vector<int> opdeg;
vector<vector<Cell>> eta;
vector<Poly> delta;
vector<Small> dred;
int mon(int e){assert(e>=0 && e<M && ix[e]>=0);return ix[e];}
int prod(int a,int b){return mon(enc[a]+enc[b]);}
void init(){
    fill(ix,ix+M,-1);
    for(int i=0;i<N;i++){
        low[i]=num;
        for(int k=0;40*k<=i;++k)for(int j=0;40*k+13*j<=i;++j)
        for(int l=0;40*k+13*j+4*l<=i;++l){
            int a=(k<<15)+(j<<12)+(l<<7)+i-40*k-13*j-4*l;
            assert(num<4096 && weight(a)==i);
            ix[a]=num;enc[num]=a;wt[num]=i;rel[num]=num-low[i];++num;
        }
    }
    low[N]=num;
    for(int d=0;d<N;d++)for(int a=0;a<low[d+1];a++){
        int e=d-wt[a];
        shift2[d][a]=cnt2[d]-low[e];
        cnt2[d]+=low[e+1]-low[e];
    }
    for(int d=0;d<N;d++)for(int a=0;a<low[d+1];a++){
        int e=d-wt[a];
        assert(cnt3[d] <= INT_MAX - cnt2[e]);
        shift3[d][a]=cnt3[d];cnt3[d]+=cnt2[e];
    }
    ifstream file("law.dat");int len;
    while(file>>len){
        Poly p;int w=-1;
        assert(len>0);
        while(len--){
            u64 code;int64_t c;
            file>>code>>c;assert(file);
            int v=mon(code&mask),t=mon((code>>B)&mask),u=mon(code>>(B*2));
            int d=wt[v]+wt[t]+wt[u];assert(w==-1||w==d);w=d;
            c=(c%P+P)%P;
            if(c)p.push_back(Trm{uint16_t(v),uint16_t(t),uint16_t(u),uint16_t(c)});
        }
        law.push_back(move(p));opdeg.push_back(w);
    }
    assert(law.size()==24 && file.eof());
    cerr<<"ring "<<P<<" weight "<<top<<" monomials "<<low[top+1]<<" ops "<<law.size()-8<<"\n";
}
int addr(int d,int v,int t,int u){return shift3[d][u]+shift2[d-wt[u]][t]+v;}
template<class T>void release(T&x){T().swap(x);}
struct Grid{
    vector<u32> a;
    vector<Trm> list;
    inline void put(int d,int v,int t,int u,int c){
        int k=addr(d,v,t,u);
        if(!a[k])list.push_back({uint16_t(v),uint16_t(t),uint16_t(u),0});
        a[k]=(a[k]+u32(c))%P+P;
    }
    Poly finish(int d){
        Poly out;out.reserve(list.size());
        for(auto z:list){
            auto &n=a[addr(d,z.v,z.t,z.u)];
            if(n>P){z.c=n-P;out.push_back(z);}
            n=0;
        }
        list.clear();out.shrink_to_fit();return out;
    }
    Poly multiply(int d,const Poly &x,const Poly&y){
        if((int)a.size()<cnt3[d])a.resize(cnt3[d]);
        for(auto i:x)for(auto j:y)put(d,prod(i.v,j.v),prod(i.t,j.t),prod(i.u,j.u),i.c*j.c);
        return finish(d);
    }
};
void laws(){
    eta.resize(low[top+1]);delta.resize(low[top+1]);dred.resize(low[top+1]);
    eta[0]={{0,0,1}};delta[0]={{0,0,0,1}};dred[0]={{0,1}};
    size_t ne=0,nd=0;
    #pragma omp parallel
    {
        Grid grid;
        for(int d=1;d<=top;++d){
            #pragma omp for schedule(dynamic)
            for(int i=low[d];i<low[d+1];i++){
                int h=__builtin_ctz(enc[i]);int j=upper_bound(bits,bits+4,h)-bits-1;
                int m=mon(enc[i]-(1<<bits[j]));
                delta[i]=grid.multiply(d,delta[m],law[4+j]);
                for(auto z:delta[i])if(!z.v && z.c%3)dred[i].push_back({z.t*4096+z.u,z.c%3});
                Poly e;for(auto z:eta[m])e.push_back({z.v,z.t,0,z.c});
                for(auto z:grid.multiply(d,e,law[j]))eta[i].push_back({z.v,z.t,z.c});
                eta[i].shrink_to_fit();
            }
        }
    }
    for(auto&v:eta)ne+=v.size();
    for(auto&v:delta)nd+=v.size();
    cerr<<"law secs "<<elapsed()<<" eta "<<ne<<" delta "<<nd<<"\n";
}

struct Frame{
    vector<int> gd,pos,gen,deg,mix,selected;
    vector<vector<int>> by,uc,pc;
    Frame():by(top+1),uc(top+1),pc(top+1){}
    int size()const{return deg.size();}
    int gens()const{return gd.size();}
    int addgen(int d){
        int start=size(),g=gens();
        assert(start+(long long)low[top-d+1]<1000000);
        gd.push_back(d);pos.push_back(start);
        for(int m=0;m<low[top-d+1];m++){
            int h=d+wt[m];
            by[h].push_back(size());
            gen.push_back(g);deg.push_back(h);mix.push_back(m);
            selected.push_back(-1);
        }
        return g;
    }
    void finish(){
        vector<char> is(size());
        for(int d=0;d<=top;d++){
            for(int k:pc[d]){assert(!is.at(k));is[k]=1;assert(deg[k]==d);}
            for(int k:by[d])if(!is[k])uc[d].push_back(k);
        }
    }
};
using Mat=vector<Row>;
struct Eq{
    vector<int> keys;vector<u32> a;
    void init(int n){if((int)a.size()<n)a.resize(n);}
    template<int p>inline void put(int k,int c){
        if(!a[k])keys.push_back(k);
        a[k]=(a[k]+c)%p+p;
    }
    template<int p> Small pop(){
        Small y;
        for(int k:keys){if(a[k]>p)y.push_back({k,int(a[k]-p)});a[k]=0;}
        keys.clear();return y;
    }
};
int inv(int k,int p){
    assert(k%3);int x=k%3;for(int i=0;i<4;i++)x=(x*((2-k*x%p+p)%p))%p;
    assert(k*x%p==1);return x;
}

// Solve for q(p) on the pivots p in weight d.
// A has the coefficients of the preceding differential on the pivots,
// b has minus the already known part of q applied to its rows.
template<int p>
void solve(const Frame& f,const Frame& h,int d,const Mat& in,Mat& q){
    const auto &pc=f.pc[d],&vars=h.by[d];
    int n=pc.size(),l=vars.size(),m=n+l;
    assert(int(in.size())==n);
    if(!n)return;
    vector<int> at(f.size(),-1),yt(h.size(),-1);
    for(int i=0;i<n;i++)at[pc[i]]=i;
    for(int i=0;i<l;i++)yt[vars[i]]=i;
    vector<vector<int>> mat(n,vector<int>(m));
    for(int i=0;i<n;i++){
        auto &a=mat[i];
        for(auto e:in[i]){
            int x=at[e.col];
            if(x>=0){assert(!e.m && a[x]==0);a[x]=e.c;}
            else for(auto z:q[e.col]){
                int j=h.pos[z.col]+prod(e.m,z.m);
                assert(h.deg.at(j)==d && yt[j]>=0);
                int &w=a[n+yt[j]];
                w=(w+int((p-e.c)*z.c))%p;
            }
        }
    }
    for(int i=0;i<n;i++){
        int j=i;
        while(j<n && mat[j][i]%3==0)++j;
        assert(j<n);swap(mat[j],mat[i]);
        auto &a=mat[i];
        int b=inv(a[i],p);
        if(b!=1)for(int k=i;k<m;k++)a[k]=a[k]*b%p;
        for(int r=0;r<n;r++)if(r!=i && mat[r][i]){
            auto &v=mat[r];int c=p-v[i];
            for(int k=i;k<m;k++)v[k]=(v[k]+c*a[k])%p;
        }
    }
    for(int i=0;i<n;i++){
        assert(q[pc[i]].empty());
        for(int a=0;a<l;a++)if(mat[i][n+a]){
            int k=vars[a];q[pc[i]].push_back({h.gen[k],uint16_t(h.mix[k]),uint16_t(mat[i][n+a])});
        }
    }
}
using GrMat=vector<Mat>;
GrMat initial(){
    GrMat out(top+1);
    out[0]={Row{{0,0,1}}};return out;
}
vector<Frame> fs;
void model(){
    fs.resize(L+1);
    auto &z=fs[0];z.addgen(0);z.pc[0].push_back(0);z.finish();
    GrMat inc=initial();
    for(int s=0;s<L;s++){
        Frame &f=fs[s],&h=fs[s+1];
        Mat q(f.size());GrMat next(top+1);Eq eq;
        for(int d=0;d<=top;d++){
            map<int,Small> piv;
            eq.init(h.size());
            for(int u:f.uc[d]){
                for(auto [i,a]:dred[f.mix[u]]){
                    int b=i/4096,c=i%4096;if(!b)continue;
                    int j=f.pos[f.gen[u]]+c;
                    for(auto v:q[j])eq.put<3>(h.pos[v.col]+b,a*v.c);
                }
                Small v=eq.pop<3>();
                Row actual;for(auto [i,a]:v)actual.push_back({i,0,uint16_t(a)});
                bool found=false;
                while(!v.empty()){
                    auto b=min_element(v.begin(),v.end(),[](auto l,auto r){return l.id<r.id;});
                    int i=b->id,c=b->c;
                    if(!piv.count(i)){
                        h.pc[d].push_back(i);
                        for(auto &y:v)y.c=y.c*c%3;
                        piv.emplace(i,move(v));found=true;break;
                    }
                    for(auto y:v)eq.put<3>(y.id,y.c);
                    for(auto y:piv.at(i))eq.put<3>(y.id,(3-c)*y.c);
                    v=eq.pop<3>();
                }
                if(!found){
                    int g=h.addgen(d);int i=h.pos[g];
                    f.selected[u]=g;
                    q[u]={{g,0,1}};
                    h.pc[d].push_back(i);
                    piv[i]={{i,1}};
                    actual.push_back({i,0,1});
                }
                next[d].push_back(move(actual));
            }
            solve<3>(f,h,d,inc[d],q);
        }
        h.finish();inc=move(next);
        cerr<<"model s "<<s+1<<" gens "<<h.gens()<<" basis "<<h.size()<<" sec "<<elapsed()<<"\n";
    }
}

// Homogeneous coefficient arrays for A[t_i]. Address a coordinate by
// its t-index in the appropriate cofree and the v-monomial.
struct CoSum{
    vector<u32> a;
    vector<Term> seen;
    vector<int> head;
    void reset(const Frame &h,int d){
        int n=0;head.resize(h.size());
        for(int i=0;i<h.size();i++){
            int m=d-h.deg[i];
            if(m<0){head[i]=-10000000;continue;}
            head[i]=n-low[m];n+=low[m+1]-low[m];
        }
        assert(n<20000000);
        if((int)a.size()<n)a.resize(n);
    }
    inline void put(int t,int v,int c){
        auto &x=a[head[t]+v];
        if(!x)seen.push_back({t,uint16_t(v),0});
        x=(x+u32(c))%P+P;
    }
    Row pop(){
        Row w;w.reserve(seen.size());
        for(auto z:seen){
            auto &x=a[head[z.col]+z.m];
            if(x>P){z.c=x-P;w.push_back(z);}
            x=0;
        }
        seen.clear();w.shrink_to_fit();return w;
    }
};
Mat moveR(const Frame& f,const Frame& h,const Mat& q){
    Mat out(f.size());
    #pragma omp parallel
    {
        CoSum w;
        for(int d=0;d<=top;d++){
            w.reset(h,d);
            #pragma omp for schedule(dynamic,3)
            for(int i=0;i<(int)f.by[d].size();i++){
                int j=f.by[d][i];
                for(auto e:q[j]){
                    int offset=h.pos[e.col];
                    for(auto z:eta[e.m])w.put(offset+z.t,z.v,z.c*e.c);
                }
                out[j]=w.pop();
            }
        }
    }
    return out;
}
GrMat adjoint(const Frame& f,const Frame& h,const Mat& moved){
    GrMat out(top+1);
    for(int d=0;d<=top;d++)out[d].resize(f.uc[d].size());
    #pragma omp parallel
    {
        CoSum w;
        for(int d=0;d<=top;d++){
            w.reset(h,d);
            #pragma omp for schedule(dynamic,3)
            for(int i=0;i<(int)f.uc[d].size();++i){
                int u=f.uc[d][i],base=f.pos[f.gen[u]];
                for(auto e:delta[f.mix[u]])for(auto a:moved[base+e.u]){
                    int v=prod(a.m,e.v);
                    int t=prod(h.mix[a.col],e.t)+h.pos[h.gen[a.col]];
                    w.put(t,v,a.c*e.c);
                }
                out[d][i]=w.pop();
            }
        }
    }
    return out;
}
Mat lift(const Frame& f,const Frame& h,const GrMat& inc){
    Mat q(f.size());
    for(int d=0;d<=top;d++){
        for(int x:f.uc[d]){
            int z=f.selected[x];if(z>=0)q[x].push_back({z,0,1});
        }
        solve<P>(f,h,d,inc[d],q);
    }
    return q;
}

vector<vector<vector<Cell>>> op;
vector<int> od;
void ops(int n){
    od={0};op.reserve(n+1);
    for(int i=0;i<n;i++){
        const auto& theta=law.at(i+8);int l=opdeg.at(i+8);
        od.push_back(l);
        vector<vector<Cell>> m(low[top+1]);
        #pragma omp parallel
        {
            Eq w;w.init(cnt2[top]);
            vector<Cell> seen;
            for(int d=l;d<=top;d++){
                #pragma omp for schedule(dynamic,2)
                for(int a=low[d-l];a<low[d-l+1];a++){
                    auto &r=m[a];int p=i==0?P:3;
                    for(auto z:eta[a])if(z.c%p)for(auto x:theta){
                        int v=prod(x.v,z.v),t=prod(x.t,z.t);
                        int k=shift2[d][t]+v;
                        auto &b=w.a[k];if(!b)seen.push_back({uint16_t(v),uint16_t(t),0});
                        b=(b+x.c*z.c)%p+p;
                    }
                    for(auto x:seen){
                        auto &b=w.a[shift2[d][x.t]+x.v];
                        if(int(b)>p){x.c=b-p;r.push_back(x);}
                        b=0;
                    }
                    seen.clear();
                }
            }
        }
        op.push_back(move(m));
    }
}
// The matrix format uses little-endian 32-bit words and 16-byte entries.
// Use character arrays for streams, copying only trivial object representations.
static_assert(CHAR_BIT==8 && endian::native==endian::little);
void word(ofstream&o,u32 x){
    char bytes[4];
    memcpy(bytes,&x,sizeof x);
    o.write(bytes,sizeof bytes);
}
string dst;
struct Entry{u32 a,b; u64 c;};
static_assert(sizeof(Entry)==16 && is_trivially_copyable_v<Entry>);
static_assert(offsetof(Entry,b)==4 && offsetof(Entry,c)==8);
void applyQ(int s,const Mat& q,int j){
    const auto &f=fs[s],&h=fs[s+1];const auto& act=j==0?eta:op[j-1];
    int off=od.at(j);
    string name=dst+"/"+(j?"m"+to_string(j):"d")+"_"+to_string(s+1);
    ofstream out(name,ios::binary);
    assert(out);word(out,f.size());word(out,h.size());word(out,s+1);word(out,4*off);
    for(int v:f.deg)word(out,4*v);
    for(int v:h.deg)word(out,4*v);
    const int p=j<=1?P:3;
    vector<Small> rows(f.size());
    #pragma omp parallel
    {
        Eq w;w.init(h.size());
        #pragma omp for schedule(dynamic,7)
        for(int i=0;i<f.size();i++){
            if(f.deg[i]+off>top)continue;
            int b=f.pos[f.gen[i]];
            for(auto a:act[f.mix[i]])for(auto e:q[b+a.t]){
                int r=h.pos[e.col]+prod(a.v,e.m);
                if(p==3)w.put<3>(r,a.c*e.c);else w.put<P>(r,a.c*e.c);
            }
            rows[i]=p==3?w.pop<3>():w.pop<P>();
        }
    }
    vector<char> buf;
    for(int i=0;i<f.size();i++){
        for(auto [k,b]:rows[i]){
            assert(f.deg[i]+off==h.deg.at(k));
            Entry entry{u32(i),u32(k),u64(b)};
            size_t offset=buf.size();
            buf.resize(offset+sizeof entry);
            memcpy(buf.data()+offset,&entry,sizeof entry);
        }
        if(buf.size()>=4096*sizeof(Entry) || i+1==f.size()){
            if(!buf.empty())out.write(buf.data(),buf.size());
            buf.clear();
        }
    }
    out.close();assert(out);
}
void compute(int mult){
    filesystem::create_directories(dst);
    ops(mult);
    cerr<<"ops sec "<<elapsed()<<"\n";
    GrMat inc=initial();
    for(int i=0;i<L;i++){
        auto &f=fs[i],&h=fs[i+1];
        Mat q=lift(f,h,inc);release(inc);
        size_t c=0;for(auto &v:q)c+=v.size();
        cerr<<"s "<<i<<" lifted "<<c<<" sec "<<elapsed()<<flush;
        for(int k=0;k<=(i+1<L?mult:0);k++)applyQ(i,q,k);
        cerr<<" applied "<<elapsed()<<flush;
        if(i+1<L){
            Mat moved=moveR(f,h,q);
            size_t k=0;for(auto &v:moved)k+=v.size();
            cerr<<" moved "<<k<<" sec "<<elapsed()<<flush;
            inc=adjoint(f,h,moved);
        }
        cerr<<" finished "<<elapsed()<<"\n";
    }
}
int main(int argc,char**argv){
    static_assert(sizeof(int)==4 && sizeof(u32)==4 && sizeof(u64)==8);
    assert(argc==4);top=304/4;L=27;assert(stoi(argv[1])==304);
    int threads=stoi(argv[2]);assert(threads>=1 && threads<=16);
    omp_set_num_threads(threads);start=omp_get_wtime();init();laws();model();
    dst=argv[3];compute(16);

}
