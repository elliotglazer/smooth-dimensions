// Filtered cofree Ext calculations through stem 288. C++20 and the standard library.
// The companion proof defines the filtered cofree resolution and elimination.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <iostream>
#include <iterator>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>
using namespace std;

namespace {
using Word = uint64_t;                 // ten 6-bit slots, smallest factor first
using Bits = uint64_t;                 // one bit per Milnor atom
using Poly = vector<Word>;             // support over F2, sorted, no repetitions
void check(bool ok, const char* why) {
    if (!ok) throw runtime_error(why);
}
void parity(Poly& p) {
    sort(p.begin(),p.end());
    size_t n = 0;
    for (auto x : p) {
        if (n && p[n-1] == x) --n;
        else p[n++] = x;
    }
    p.resize(n);
}
void add(Poly& p, const Poly& q) {
    Poly z;
    set_symmetric_difference(p.begin(),p.end(),q.begin(),q.end(),back_inserter(z));
    p.swap(z);
}

constexpr int T = 292;
constexpr int N = 45; // 1<=i, 0<=j, i+j<=9
int I[N+1], J[N+1], D[N+1], F[N+1], index_of[10][10];
vector<pair<int,int>> pool;
void setup() {
    int n=0;
    for (int j=8; j>=0; --j) for (int i=1; i+j<=9; ++i) {
        int l=++n;
        index_of[i][j]=l;
        I[l]=i; J[l]=j;
        D[l]=((1<<i)-1)<<j; F[l]=2*i-1;
        pool.emplace_back(D[l],l);
    }
    check(n==N,"atom count");
    sort(pool.rbegin(),pool.rend());
}
int first(Word v) { return int(v & 63); }
int length(Word v) { return (int(bit_width(v))+5)/6; }
int fil(Word v) {
    int m=0;
    for (; v; v >>= 6) m+=F[first(v)];
    return m;
}
int degree(Word v) {
    int t=0;
    for (; v; v >>= 6) t+=D[first(v)];
    return t;
}
Word insert(Word v,int j) {
    if (!v || j<=first(v)) return (v<<6) | j;
    return (insert(v>>6,j)<<6) | first(v);
}
int top(const Poly& p) {
    int m=-1;
    for (Word v:p) m=max(m,fil(v));
    return m;
}
Poly layer(const Poly& p,int m) {
    Poly z;
    for (Word v:p) if (fil(v)==m) z.push_back(v);
    return z;
}
void enumerate(Poly& p,int q,int t,int start=0,Word v=0) {
    if (q==0) { if (t==0) p.push_back(v); return; }
    for (int k=start; k<N; ++k) {
        auto [d,j]=pool[k];
        if (q*d<t) break;
        if (t-d>=q-1) enumerate(p,q-1,t-d,k,insert(v,j));
    }
}

Bits bit(int i,int j) {
    if (!i) return 0;
    check(i<=9 && j<=8 && i+j<=9, "Milnor atom overflow");
    return Bits(1)<<index_of[i][j];
}
int mfil(Bits a) {
    int m=0;
    for (; a; a &= a-1) m+=F[countr_zero(a)];
    return m;
}
Bits times(Bits a, Bits b) {
    while (a&b) {
        Bits carry=0;
        for (Bits x=a&b; x; x &= x-1) {
            int l=countr_zero(x);
            carry |= bit(I[l],J[l]+1);
        }
        a ^= b;
        b=carry;
    }
    return a|b;
}
struct Pair { Bits a,b; int cost; };
using Terms=vector<Pair>;
unordered_map<Bits,shared_ptr<Terms>> cached;
size_t entries=0;
shared_ptr<Terms> coproduct(Bits x) {
    auto it=cached.find(x);
    if (it!=cached.end()) return it->second;
    auto out=make_shared<Terms>();
    if (!x) out->push_back({0,0,0});
    else {
        int l=countr_zero(x),i=I[l],j=J[l],m=mfil(x);
        auto u=coproduct(x & (x-1));
        for (auto [a,b,c]:*u) for (int k=0; k<=i; ++k) {
            Bits left=times(a,bit(i-k,j+k)), right=times(b,bit(k,j));
            int cost=m-mfil(left)-mfil(right);
            check(cost>=0,"negative drop");
            out->push_back({left,right,cost});
        }
    }
    // Eviction affects time only. Recursive callers hold shared references.
    if (entries>900000) { cached.clear(); entries=0; }
    entries+=out->size();
    cached.emplace(x,out);
    return out;
}

// theta(v,x) at exactly the requested filtration drop. Direct-mapped
// memoization checks the entire key, so collisions only cause recomputation.
struct Cell { Word v=0; Bits key=0; Poly value; };
constexpr int CAP=1<<20;
vector<Cell> memo(CAP);
int minimum(Bits x) { return x ? popcount(x)-1 : 1; }
Poly theta(Word v,Bits x,int drop) {
    if (drop==0) {
        if (has_single_bit(x)) return {insert(v,countr_zero(x))};
        return {};
    }
    if (!v || (x && countr_zero(x)<=first(v))) return {};
    check(drop>0 && drop<256 && length(v)<=9, "theta indices");
    Bits key=x | (Bits(drop)<<48);
    Word hash=(v*Word(0x9e3779b97f4a7c15ULL)) ^ (key*Word(0xd6e8feb86659fd93ULL));
    hash^=hash>>30; hash*=Word(0xbf58476d1ce4e5b9ULL); hash^=hash>>27;
    Cell& c=memo[hash & (CAP-1)];
    if (c.v==v && c.key==key) return c.value;
    Word u=v>>6; Bits y=Bits(1)<<first(v);
    auto terms=coproduct(x|y);
    Poly out;
    for (auto [a,b,k]:*terms) {
        if ((a==y && b==x) || k>drop) continue;
        if (a && (!u || countr_zero(a)<=first(u)) && !has_single_bit(a)) continue;
        for (int r=minimum(a); r<=drop-k-minimum(b); r+=2) {
            int q=drop-k-r;
            for (Word w:theta(u,a,r)) {
                auto p=theta(w,b,q);
                out.insert(out.end(),p.begin(),p.end());
            }
        }
    }
    parity(out);
    c=Cell{v,key,out};
    return out;
}
Poly component(const Poly& p,int m) {
    Poly z;
    for (Word v:p) if (fil(v)>m) {
        int r=fil(v)-m;
        check((r & 1)!=0, "wrong filtration parity");
        for (Word w:theta(v,0,r)) {
            check(length(w)==length(v)+1 && degree(w)==degree(v) && fil(w)==m,
                  "wrong theta degree");
            z.push_back(w);
        }
    }
    parity(z);
    return z;
}
bool cycle(const Poly& p) {
    for (int m=top(p)-1; m>=0; m-=2) if (!component(p,m).empty()) return false;
    return true;
}

// Each pivot has an image and a witness whose differential begins there.
struct Span {
    unordered_map<Word,pair<Poly,Poly>> rows;
    void reduce(Poly& image,Poly& witness,bool all=false) const {
        Poly rem;
        while (!image.empty()) {
            auto it=rows.find(image.back());
            if (it==rows.end()) {
                if (!all) return;
                rem.push_back(image.back());
                image.pop_back();
            } else {
                add(image,it->second.first);
                add(witness,it->second.second);
            }
        }
        if (all) {
            reverse(rem.begin(),rem.end());
            image.swap(rem);
        }
    }
    bool addRow(Poly& image,Poly& witness) {
        reduce(image,witness);
        if (image.empty()) return false;
        Word pivot=image.back();
        rows.emplace(pivot,make_pair(move(image),move(witness)));
        return true;
    }
    Poly quotient(Poly image) const {
        Poly witness;
        reduce(image,witness,true);
        return image;
    }
};

struct Work {
    int last,t,cut;
    array<Span,11> bd;
    array<vector<Poly>,11> survive;
    // If cut>0 we only seek incoming boundaries at or above that filtration.
    Work(int last,int t,int cut=0):last(last),t(t),cut(cut) {
        check(1<=last && last<=9 && 1<=t && t<=T,"cohomological range");
        for (int s=1;s<=last;++s) {
            Poly mon;
            enumerate(mon,s,t);
            for (Word v:mon) if (fil(v)>cut && !bd[s].rows.contains(v)) {
                Poly a=theta(v,0,1), p{v};
                if (!bd[s+1].addRow(a,p)) survive[s].push_back(move(p));
            }
        }
        for (int drop=3; active(drop); drop+=2) {
            if (t==216) {
                map<int,int> cnt;
                for (const Poly& p:survive[last]) if (top(p)>=cut+drop) ++cnt[top(p)];
                cout<<"Possible source filtrations for drop "<<drop;
                for (auto [j,k]:cnt) cout<<" "<<j<<"("<<k<<")";
                cout<<"\n";
            }
            step(drop);
        }
    }
    bool active(int drop) const {
        for (int s=1;s<=last;++s)
            for (const Poly& p:survive[s])
                if (top(p)-drop>=max(cut,s+1)) return true;
        return false;
    }
    void step(int drop) {
        for (int s=1;s<=last;++s) {
            vector<Poly> cand;
            for (auto& w:survive[s]) {
                int j=top(w), u=j-drop;
                if (u<max(cut,s+1)) {
                    if (!cut || j>=cut+drop) cand.push_back(move(w));
                    continue;
                }
                Poly a=component(w,u);
                if (bd[s+1].addRow(a,w)) continue;
                check(top(w)==j,"leading term changed filtration");
                cand.push_back(move(w));
            }
            // Retain a basis modulo incoming boundaries, including this page.
            survive[s].clear();
            Span keep;
            for (auto& w:cand) {
                auto a=bd[s].quotient(layer(w,top(w)));
                Poly unused;
                if (keep.addRow(a,unused)) survive[s].push_back(move(w));
            }
        }
    }
};
Poly group(int n, int s, int expected) {
    Work w(s,n+s);
    const auto& v=w.survive[s];
    check(v.size()==size_t(expected!=0),"Ext dimension");
    if (expected) {
        check(top(v[0])==expected && cycle(v[0]),"wrong filtration or invalid cycle");
        cout<<"E("<<n<<","<<s<<") dim 1 m="<<expected<<"\n";
        return v[0];
    }
    cout<<"E("<<n<<","<<s<<") zero\n";
    return {};
}
Word hs(initializer_list<int> indices) {
    Word x=0; for (int j:indices) x=insert(x,index_of[1][j]); return x;
}

// Multiply by a primitive using the entire filtered operation.
Poly multiply(const Poly& p,int j) {
    Poly z;
    for (Word v:p) {
        check(length(v)<10 && degree(v)+(1<<j)<=T,"product range");
        Bits b=bit(1,j);
        for (int r=0;r<=fil(v)-length(v);r+=2) {
            auto a=theta(v,b,r);
            z.insert(z.end(),a.begin(),a.end());
        }
    }
    parity(z);
    return z;
}
// Return the filtration of the class, or zero if it is a boundary.
// Whenever the highest part is hit, subtract the full boundary by witness.
int class_filtration(Poly x,int n,int s) {
    check(2<=s && s<=9,"product dimensions");
    for (Word v:x) check(degree(v)==n+s && length(v)==s,"class degree");
    check(cycle(x),"product is not closed");
    Work w(s-1,n+s);
    while (!x.empty()) {
        int m=top(x);
        Poly part=layer(x,m), witness;
        w.bd[s].reduce(part,witness);
        if (!part.empty()) return m;
        for (int j=top(witness)-1;j>=s;j-=2) {
            auto a=component(witness,j);
            add(x,a);
        }
        check(top(x)<m,"failed boundary cancellation");
    }
    return 0;
}
void product(Poly x,int n,int s,int expected) {
    int m=class_filtration(move(x),n,s);
    cout<<"Product at ("<<n<<","<<s<<") ";
    if (m) cout<<"nonzero m="<<m<<"\n";
    else cout<<"zero\n";
    check(m==expected,"wrong product filtration");
}
void primitive_product(int n,initializer_list<int> js,bool nonzero=true) {
    int s=int(js.size());
    product({hs(js)},n,s,nonzero?s:0);
}
void incoming(int n,int s) {
    for (int j=1;j<=s-2;++j) group(n+1,j,0);
}
void low_products() {
    primitive_product(144,{1,1,4,7});
    primitive_product(158,{1,4,4,7});
    primitive_product(160,{1,1,5,7});
    primitive_product(192,{1,1,1,6,6,6});
    primitive_product(256,{1,8});
    primitive_product(264,{1,1,3,8});
    primitive_product(288,{1,1,5,8});
    for (int n:{144,158,160,264,288}) incoming(n,4);
    for (int n:{168,192,276}) incoming(n,6);
    auto g=group(20,4,12);
    product(multiply(multiply(g,1),8),276,6,14);

    // f_1 is outside the span of h1^2 h3 h5. Check both options.
    Work a(4,44);
    check(a.survive[4].size()==2,"wrong E(40,4)");
    Poly f,low{hs({1,1,3,5})};
    for (auto& v:a.survive[4]) {
        check(cycle(v),"bad E(40,4) cycle");
        if (top(v)==12) f=v;
    }
    check(!f.empty(),"no upper generator at (40,4)");
    product(low,40,4,4);
    for (int j=0;j<=1;++j) {
        product(multiply(multiply(f,1),7),168,6,10);
        add(f,low);
    }

    // Optional 140-stem test with its incoming sources and h1 test.
    auto d=group(14,4,12);
    auto y=multiply(multiply(d,6),6);
    product(y,140,6,14);
    product(multiply(y,1),141,7,15);
    for (int s=1;s<=4;++s) group(141,s,s<3?0:s);
    group(142,5,5);
    primitive_product(141,{3,3,7});
    primitive_product(141,{0,3,3,7});
    primitive_product(142,{0,0,0,4,7});
    primitive_product(142,{1,3,3,7},false);
    primitive_product(14,{0,0,3,3},false);
    primitive_product(141,{4,6,6},false);
}
void checks() {
    setup();
    low_products();
    for (int s=1;s<=6;++s) group(205,s,s==5?9:0);
    group(207,7,15);
    group(207,8,0);
    group(124,4,0);
    group(125,3,0);
    for (int s=1;s<=3;++s) group(80,s,0);
    check(group(3,2,2)==Poly{hs({0,2})},"expected h0 h2");
    {
        Work a(7,85), b(8,87);
        vector<int> f,g;
        for (auto& x:a.survive[7]) {
            f.push_back(top(x));
            check(cycle(x),"invalid degree-seven cycle");
            Poly y;
            for (Word v:layer(x,top(x))) y.push_back(insert(v,index_of[1][1]));
            parity(y);
            check(b.bd[8].quotient(y).empty(),"h1 action at stem 78");
        }
        for (auto& x:b.survive[8]) {
            g.push_back(top(x));
            check(cycle(x),"invalid degree-eight cycle");
        }
        sort(f.begin(),f.end());
        sort(g.begin(),g.end());
        check(f==vector<int>({7,19}) && g==vector<int>({20,24}),"stem 78 filtrations");
        cout<<"h1 E(78,7) zero by filtrations (7,19) -> (20,24)\n";
    }
    for (int i:{5,6}) {
        auto x=hs({0,i,i});
        Work w(2,degree(x));
        check(cycle({x}) && !w.bd[3].quotient({x}).empty(),"h0 hi^2");
    }
    auto h5four=hs({5,5,5,5});
    Work k(3,degree(h5four));
    check(k.bd[4].quotient({h5four}).empty(),"h5^4");
    cout<<"h0 h5^2 and h0 h6^2 nonzero, h5^4 zero\n";

    auto x=group(76,6,22);
    // Negative test. Delete a term with nonzero differential.
    bool tested=false;
    for (Word v:x) if (!cycle({v})) {
        Poly corrupt=x; add(corrupt,{v});
        check(!cycle(corrupt),"bad cycle accepted");
        tested=true; break;
    }
    check(tested,"missing invalid-cycle test");
    Poly leading;
    for (Word v:layer(x,22)) {
        for (int j:{1,1,1,7}) v=insert(v,index_of[1][j]);
        check(degree(v)==216 && fil(v)==26 && length(v)==10,"product indices");
        leading.push_back(v);
    }
    parity(leading);
    Work w(9,216,26);
    auto residual=w.bd[10].quotient(leading);
    check(!residual.empty(),"product was hit");
    // Negative test. The leading term of a known boundary must reduce to zero.
    auto it=w.bd[10].rows.begin();
    while (it!=w.bd[10].rows.end() && fil(it->first)!=26) ++it;
    check(it!=w.bd[10].rows.end(),"missing boundary");
    auto boundary=component(it->second.second,26);
    check(!boundary.empty() && w.bd[10].quotient(boundary).empty(),"boundary accepted");
    cout<<"h1^3 h7 x nonzero at (206,10) m=26\n";
    cout<<"Rejected a corrupted cycle and a boundary.\n";
}
} // namespace
int main() {
    try { checks(); }
    catch (const exception& e) { cerr<<"FAILED "<<e.what()<<"\n"; return 1; }
}
