#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <limits>
#include <memory>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

using std::uint32_t;
using std::uint64_t;
using U128 = unsigned __int128;

struct U128Hash {
    size_t operator()(U128 x) const noexcept {
        uint64_t lo=(uint64_t)x, hi=(uint64_t)(x>>64);
        lo ^= hi + 0x9e3779b97f4a7c15ULL + (lo<<6) + (lo>>2);
        lo ^= lo >> 30; lo *= 0xbf58476d1ce4e5b9ULL;
        lo ^= lo >> 27; lo *= 0x94d049bb133111ebULL;
        return (size_t)(lo ^ (lo>>31));
    }
};

static inline int dna_code(char c) {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return -1;
    }
}
static inline char dna_char(int x) { return "ACGT"[x & 3]; }

class KmerTable {
public:
    explicit KmerTable(size_t initial = (1u << 20)) { init(initial); }
    void init(size_t n) {
        size_t cap = 1;
        while (cap < n) cap <<= 1;
        keys.assign(cap, 0);
        counts.assign(cap, 0);
        marks.assign(cap, 0);
        mask = cap - 1;
        used = 0;
    }
    void add(U128 code) {
        U128 key = code + 1;
        if (used * 10 >= keys.size() * 7) grow();
        size_t p = hash(code) & mask;
        while (true) {
            U128 k = keys[p];
            if (k == 0) {
                keys[p] = key;
                counts[p] = 1;
                ++used;
                return;
            }
            if (k == key) {
                if (counts[p] != 255) ++counts[p];
                return;
            }
            p = (p + 1) & mask;
        }
    }
    uint32_t get(U128 code) const {
        U128 key = code + 1;
        size_t p = hash(code) & mask;
        while (true) {
            U128 k = keys[p];
            if (k == 0) return 0;
            if (k == key) return counts[p];
            p = (p + 1) & mask;
        }
    }
    size_t size() const { return used; }
    bool marked(U128 code) const { return marks[slot(code)]; }
    void mark(U128 code) { marks[slot(code)] = 1; }
    template<class F> void each(F&& f) const {
        for (size_t i = 0; i < keys.size(); ++i)
            if (keys[i]) f(keys[i] - 1, counts[i]);
    }
private:
    std::vector<U128> keys;
    std::vector<uint8_t> counts;
    std::vector<uint8_t> marks;
    size_t mask = 0, used = 0;
    static inline uint64_t hash(U128 x) {
        uint64_t lo=(uint64_t)x, hi=(uint64_t)(x>>64);
        x = (U128)(lo ^ (hi + 0x9e3779b97f4a7c15ULL + (lo<<6) + (lo>>2)));
        uint64_t y=(uint64_t)x;
        y ^= y >> 30;
        y *= 0xbf58476d1ce4e5b9ULL;
        y ^= y >> 27;
        y *= 0x94d049bb133111ebULL;
        return y ^ (y >> 31);
    }
    void grow() {
        std::vector<U128> oldk;
        std::vector<uint8_t> oldc, oldm;
        oldk.swap(keys); oldc.swap(counts);
        oldm.swap(marks);
        size_t old_used = used;
        size_t cap = oldk.size() << 1;
        keys.assign(cap, 0); counts.assign(cap, 0); marks.assign(cap, 0); mask = cap - 1; used = 0;
        for (size_t i = 0; i < oldk.size(); ++i) if (oldk[i]) {
            U128 code = oldk[i] - 1;
            size_t p = hash(code) & mask;
            while (keys[p]) p = (p + 1) & mask;
            keys[p] = oldk[i]; counts[p] = oldc[i]; marks[p] = oldm[i]; ++used;
        }
        (void)old_used;
    }
    size_t slot(U128 code) const {
        U128 key=code+1; size_t p=hash(code)&mask;
        while(keys[p] && keys[p]!=key) p=(p+1)&mask;
        return p;
    }
};

struct FastqReader {
    FILE* fp = nullptr;
    bool pipe = false;
    explicit FastqReader(const std::string& path) {
        if (path.size() >= 3 && path.substr(path.size()-3) == ".gz") {
            std::string cmd = "gzip -cd -- '";
            for (char c : path) { if (c == '\'') cmd += "'\\''"; else cmd += c; }
            cmd += "'";
            fp = popen(cmd.c_str(), "r"); pipe = true;
        } else fp = std::fopen(path.c_str(), "rb");
        if (!fp) throw std::runtime_error("cannot open reads: " + path);
    }
    ~FastqReader() { if (fp) pipe ? pclose(fp) : fclose(fp); }
    bool line(std::string& out) {
        out.clear();
        char buf[1 << 16];
        while (true) {
            if (!std::fgets(buf, sizeof(buf), fp)) return !out.empty();
            size_t n = std::strlen(buf);
            out.append(buf, n);
            if (n && buf[n-1] == '\n') { out.pop_back(); if (!out.empty() && out.back()=='\r') out.pop_back(); return true; }
        }
    }
    bool next(std::string& seq, std::string* header=nullptr) {
        std::string h, plus, qual;
        if (!line(h)) return false;
        if (header) *header=h;
        if (!line(seq) || !line(plus) || !line(qual)) return false;
        return true;
    }
};

static inline uint64_t mix64(uint64_t x) {
    x ^= x >> 30; x *= 0xbf58476d1ce4e5b9ULL;
    x ^= x >> 27; x *= 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

struct LongAssembler {
    struct Mini { uint64_t h; int pos; bool rev; };
    struct Occ { int id; int pos; bool rev; };
    struct Edge { int to=-1, ov=0; double id=0; };
    std::vector<std::string> reads;
    std::vector<std::vector<Mini>> minis;
    std::unordered_map<uint64_t,std::vector<Occ>> index;
    std::vector<Edge> best;
    int k, win;
    double min_identity;

    LongAssembler(int kk, int ww, double ident): k(kk),win(ww),min_identity(ident) {}
    static std::string rc(const std::string& s) {
        std::string r(s.size(),'N');
        for (size_t i=0;i<s.size();++i) {
            char c=s[s.size()-1-i];
            r[i]=(c=='A'||c=='a')?'T':(c=='C'||c=='c')?'G':(c=='G'||c=='g')?'C':(c=='T'||c=='t')?'A':'N';
        }
        return r;
    }
    std::vector<Mini> make_minis(const std::string& s) const {
        struct K { uint64_t h; int pos; bool rev; };
        std::vector<K> km;
        if ((int)s.size()<k) return {};
        uint64_t mask=(1ULL<<(2*k))-1, f=0,r=0;
        for (int i=0;i<k;i++) { int b=dna_code(s[i]); if(b<0) { f=r=0; continue; } f=(f<<2)|b; r|=uint64_t(3-b)<<(2*i); }
        bool valid=true;
        for (int i=0;i+k<=(int)s.size();++i) {
            if (i>0) {
                int b=dna_code(s[i+k-1]);
                if (b<0) { valid=false; f=r=0; }
                else if (!valid) {
                    f=r=0; bool ok=true;
                    for(int j=0;j<k;j++){int q=dna_code(s[i+j]);if(q<0){ok=false;break;}f=(f<<2)|q;r|=uint64_t(3-q)<<(2*j);}
                    valid=ok;
                } else { f=((f<<2)&mask)|uint64_t(b); r=(r>>2)|uint64_t(3-b)<<(2*(k-1)); }
            }
            if (!valid) continue;
            bool rev=r<f; uint64_t c=rev?r:f;
            km.push_back({mix64(c),i,rev});
        }
        std::vector<int> dq; size_t head=0; int last=-1;
        std::vector<Mini> out;
        for (int i=0;i<(int)km.size();++i) {
            while ((int)dq.size()>(int)head && km[dq.back()].h>=km[i].h) dq.pop_back();
            dq.push_back(i);
            while ((int)dq.size()>(int)head && km[dq[head]].pos <= km[i].pos-win) ++head;
            if (km[i].pos>=win-1 && (last<0 || dq[head]!=last)) {
                last=dq[head]; out.push_back({km[last].h,km[last].pos,km[last].rev});
            }
            if (head>1024 && head*2>dq.size()) { dq.erase(dq.begin(),dq.begin()+head); head=0; }
        }
        // Keep the index bounded while retaining enough anchors for overlap
        // voting. Consecutive minimizers are highly redundant.
        std::vector<Mini> thin;
        for (size_t i=0;i<out.size();i+=3) thin.push_back(out[i]);
        return thin;
    }
    void add_read(const std::string& s) {
        if (s.size()<500) return;
        int id=reads.size(); reads.push_back(s);
        minis.push_back(make_minis(s));
        for (auto m:minis.back()) {
            auto& v=index[m.h];
            if (v.size()<40) v.push_back({id,m.pos,m.rev});
        }
    }
    void find_edges() {
        int n=reads.size(); best.assign(2*n,{});
        for (int a=0;a<n;++a) {
            std::unordered_map<uint64_t,uint16_t> votes;
            votes.reserve(minis[a].size()*8+16);
            for (auto m:minis[a]) {
                auto it=index.find(m.h); if(it==index.end() || it->second.size()>40) continue;
                for (auto o:it->second) {
                    if(o.id==a) continue;
                    bool brev=(m.rev!=o.rev);
                    int bp=brev ? (int)reads[o.id].size()-k-o.pos : o.pos;
                    int off=m.pos-bp;
                    if(off < -32768 || off > 32767) continue;
                    uint64_t key=(uint64_t(o.id)<<33) | (uint64_t(off+32768)<<1) | uint64_t(brev);
                    auto z=votes.find(key); if(z==votes.end()) votes.emplace(key,1); else if(z->second<65535) ++z->second;
                }
            }
            for(auto const& q:votes) {
                if(q.second<3) continue;
                int b=(int)(q.first>>33); bool brev=(q.first>>0)&1;
                int off=(int)((q.first>>1)&65535)-32768;
                if(b==a || off<=0) continue;
                const std::string& x=reads[a];
                std::string y=brev?rc(reads[b]):reads[b];
                int ov=(int)x.size()-off;
                if(ov<1000 || off+(int)y.size() <= (int)x.size()) continue;
                int same=0;
                for(int j=0;j<ov;++j) if(x[off+j]==y[j]) ++same;
                double ident=double(same)/ov;
                if(ident<min_identity) continue;
                int from=2*a, to=2*b+(brev?1:0);
                double score=ov*ident;
                if(best[from].to<0 || score>best[from].ov*best[from].id) best[from]={to,ov,ident};
                int rfrom=2*b+(brev?0:1), rto=2*a+1;
                if(best[rfrom].to<0 || score>best[rfrom].ov*best[rfrom].id) best[rfrom]={rto,ov,ident};
            }
        }
    }
    std::string oriented(int state) const { int id=state>>1; return (state&1)?rc(reads[id]):reads[id]; }
    void assemble(const std::string& outpath) {
        find_edges(); int n=reads.size();
        std::vector<int> indeg(2*n,0);
        for(auto e:best) if(e.to>=0) ++indeg[e.to];
        std::vector<uint8_t> used(n,0);
        std::vector<std::string> contigs;
        auto build=[&](int st) {
            std::string s=oriented(st); int cur=st;
            while(best[cur].to>=0 && indeg[best[cur].to]==1) {
                Edge e=best[cur]; int ni=e.to, id=ni>>1;
                if(used[id]) break;
                std::string z=oriented(ni);
                if(e.ov>=(int)z.size()) break;
                s.append(z.data()+e.ov,z.size()-e.ov); used[id]=1; cur=ni;
            }
            return s;
        };
        for(int st=0;st<2*n;++st) {
            int id=st>>1; if(used[id] || (indeg[st]!=0 && best[st].to<0)) continue;
            used[id]=1; std::string s=build(st); if(s.size()>=500) contigs.push_back(std::move(s));
        }
        // A circular component has no source. Emit it once from an unused read.
        for(int st=0;st<2*n;++st) { int id=st>>1; if(used[id]) continue; used[id]=1; std::string s=build(st); if(s.size()>=500) contigs.push_back(std::move(s)); }
        std::sort(contigs.begin(),contigs.end(),[](const auto&a,const auto&b){return a.size()>b.size();});
        std::ofstream out(outpath); size_t no=0;
        for(auto&s:contigs) { out<<">long_contig_"<<no++<<" len="<<s.size()<<"\n"; for(size_t i=0;i<s.size();i+=80) out.write(s.data()+i,std::min<size_t>(80,s.size()-i))<<'\n'; }
        size_t edges=0; for(auto e:best) if(e.to>=0) ++edges;
        std::cerr<<"long_reads="<<n<<" minimizers="<<index.size()<<" edges="<<edges<<" contigs="<<contigs.size()<<"\n";
    }
};

static inline U128 canon(U128 f, U128 r) { return f < r ? f : r; }

struct GraphAssembler {
    int k;
    U128 mask;
    int cutoff;
    KmerTable table;
    size_t reads_seen = 0;
    size_t reads_used = 0;
    uint64_t bases_used = 0;

    explicit GraphAssembler(int kk, int cc) : k(kk), mask((U128(1) << (2*kk)) - 1), cutoff(cc), table(1u<<20) {}

    void add_read(const std::string& s) {
        if ((int)s.size() < k) return;
        U128 f=0, r=0;
        for (int i=0;i<k;i++) {
            int b=dna_code(s[i]); if (b<0) { add_segments(s); return; }
            f=(f<<2)|U128(b);
            r |= U128(3-b) << (2*i);
        }
        table.add(canon(f,r));
        for (size_t i=k;i<s.size();++i) {
            int b=dna_code(s[i]); if (b<0) { add_segments(s); return; }
            f=((f<<2)&mask)|U128(b);
            r=(r>>2)|U128(3-b)<<(2*(k-1));
            table.add(canon(f,r));
        }
        ++reads_used; bases_used += s.size();
    }
    void add_segments(const std::string& s) {
        size_t st=0;
        for (size_t i=0;i<=s.size();++i) if (i==s.size() || dna_code(s[i])<0) {
            if (i-st >= (size_t)k) add_read(s.substr(st,i-st));
            st=i+1;
        }
    }
    uint32_t count(U128 oriented) const {
        U128 x=oriented, rr=0;
        for (int i=0;i<k;i++) { rr |= U128(3-(x&3)) << (2*(k-1-i)); x>>=2; }
        return table.get(canon(oriented,rr));
    }
    bool present(uint64_t oriented) const { return count(oriented) >= (uint32_t)cutoff; }
    int left_degree(U128 s, U128* only=nullptr) const {
        int d=0; U128 first=0;
        for (int b=0;b<4;b++) {
            U128 x=(s>>2) | (U128(b)<<(2*(k-1)));
            if (present(x)) { ++d; first=x; }
        }
        if (only) *only=first;
        return d;
    }
    int right_degree(U128 s, U128* only=nullptr, int* base=nullptr) const {
        int d=0; U128 first=0; int fb=-1;
        for (int b=0;b<4;b++) {
            U128 x=((s<<2)&mask)|U128(b);
            if (present(x)) { ++d; first=x; fb=b; }
        }
        if (only) *only=first;
        if (base) *base=fb;
        return d;
    }
    // A low-count one-base branch is normally a sequencing-error bubble. At
    // such a node retain the substantially better supported edge; equal-depth
    // branches (repeats or strains) remain a hard stop.
    bool choose_right(U128 s, U128& nx, int& base) const {
        struct E { uint32_t c; U128 x; int b; } e[4];
        int n=0;
        for (int b=0;b<4;b++) {
            U128 x=((s<<2)&mask)|U128(b); uint32_t c=count(x);
            if (c >= (uint32_t)cutoff) e[n++]={c,x,b};
        }
        if (!n) return false;
        std::sort(e,e+n,[](const E&a,const E&b){return a.c>b.c;});
        if (n==1 || e[0].c >= 2*e[1].c || (e[1].c <= 2 && e[0].c >= 4)) {
            nx=e[0].x; base=e[0].b; return true;
        }
        return false;
    }
    std::string decode(U128 x) const {
        std::string s(k,'A');
        for (int i=k-1;i>=0;--i) { s[i]=dna_char(x&3); x>>=2; }
        return s;
    }
    std::string walk(U128 seed) {
        U128 cur=seed;
        std::string out=decode(cur);
        while (true) {
            U128 nx=0; int b=-1;
            if (right_degree(cur) != 1 && !choose_right(cur,nx,b)) break;
            if (right_degree(cur) == 1) right_degree(cur,&nx,&b);
            U128 rr=0, t=nx;
            for (int i=0;i<k;i++) { rr |= U128(3-(t&3)) << (2*(k-1-i)); t>>=2; }
            U128 ck=canon(nx,rr);
            if (!present(nx) || table.marked(ck)) break;
            out.push_back(dna_char(b));
            table.mark(ck);
            cur=nx;
        }
        return out;
    }
    bool support_ok(const std::string& s) const {
        if ((int)s.size()<k) return false;
        U128 f=0,r=0; uint64_t sum=0; size_t n=0, strong=0;
        for(int i=0;i<k;i++){int b=dna_code(s[i]);if(b<0)return false;f=(f<<2)|U128(b);r|=U128(3-b)<<(2*i);}
        for(size_t i=0;;++i){uint32_t c=table.get(canon(f,r));if(c<2)return false;sum+=c;++n;if(c>=3)++strong;
            if(i+k>=s.size())break;int b=dna_code(s[i+k]);if(b<0)return false;f=((f<<2)&mask)|U128(b);r=(r>>2)|U128(3-b)<<(2*(k-1));}
        return strong*10>=n*8 && double(sum)/n>=3.0;
    }
    static U128 reverse_comp(U128 x, int k) {
        U128 r=0;
        for (int i=0;i<k;i++) { r |= U128(3-(x&3)) << (2*(k-1-i)); x>>=2; }
        return r;
    }
    void assemble(const std::string& outpath) {
        std::ofstream out(outpath);
        if (!out) throw std::runtime_error("cannot open output");
        std::vector<std::string> contigs;
        size_t walks=0, maxwalk=0, over100=0;
        size_t n=0;
        table.each([&](U128 code, uint32_t c) {
            if (c < (uint32_t)cutoff) return;
            ++n;
            if (table.marked(code)) return;
            int ld=left_degree(code), rd=right_degree(code);
            if (ld==1 && rd==1) return;
            table.mark(code);
            std::string s=walk(code);
            ++walks; maxwalk=std::max(maxwalk,s.size()); if(s.size()>=100) ++over100;
            if (s.size()>=500 && support_ok(s)) contigs.push_back(std::move(s));
        });
        // Pure cycles have no break vertex. Emit each unvisited cycle once.
        table.each([&](U128 code, uint32_t c) {
            if (c < (uint32_t)cutoff || table.marked(code)) return;
            table.mark(code);
            std::string s=walk(code);
            ++walks; maxwalk=std::max(maxwalk,s.size()); if(s.size()>=100) ++over100;
            if (s.size()>=500 && support_ok(s)) contigs.push_back(std::move(s));
        });
        std::sort(contigs.begin(),contigs.end(),[](const auto&a,const auto&b){return a.size()>b.size();});
        size_t id=0;
        for (auto& s:contigs) {
            out << ">unitig_" << id++ << " len=" << s.size() << "\n";
            for (size_t i=0;i<s.size();i+=80) out.write(s.data()+i,std::min<size_t>(80,s.size()-i)) << '\n';
        }
        std::cerr << "kmers=" << table.size() << " walks=" << walks << " maxwalk=" << maxwalk
                  << " over100=" << over100 << " retained_contigs=" << contigs.size()
                  << " reads=" << reads_used << " bases=" << bases_used << "\n";
    }
};

static std::vector<std::string> split_csv(const std::string& x) {
    std::vector<std::string> a; size_t st=0;
    for (size_t i=0;i<=x.size();++i) if (i==x.size() || x[i]==',') { a.push_back(x.substr(st,i-st)); st=i+1; }
    return a;
}
static std::string dirname_of(const std::string& p) {
    size_t x=p.find_last_of("/"); return x==std::string::npos ? "." : p.substr(0,x);
}
static std::string join_path(const std::string& d,const std::string& p) {
    if (!p.empty() && p[0]=='/') return p;
    return d + "/" + p;
}

int main(int argc,char**argv) {
    if (argc<4) { std::cerr<<"usage: assembler manifest out.fa threads\n"; return 2; }
    std::string manifest=argv[1], out=argv[2];
    int threads=std::atoi(argv[3]); (void)threads;
    std::ifstream mf(manifest); if (!mf) { std::cerr<<"cannot read manifest\n"; return 2; }
    std::string line; std::getline(mf,line);
    std::string tech, files;
    if (std::getline(mf,line)) {
        size_t a=line.find('\t'), b=line.find('\t',a+1);
        if (a!=std::string::npos && b!=std::string::npos) { tech=line.substr(a+1,b-a-1); files=line.substr(b+1); }
    }
    if (tech.empty()) { std::cerr<<"manifest has no sample\n"; return 2; }
    auto fs=split_csv(files); std::string base=dirname_of(manifest);
    for (auto& f:fs) f=join_path(base,f);
    if (tech=="illumina") {
        int k=31; int cutoff=2;
        GraphAssembler a(k,cutoff);
        for (auto& f:fs) {
            FastqReader r(f); std::string s;
            while (r.next(s)) {
                ++a.reads_seen;
                if (a.reads_used >= 20000000) break;
                a.add_read(s);
            }
        }
        a.assemble(out);
    } else {
        int lk = tech=="ont" ? 13 : 15;
        double ident = tech=="ont" ? 0.82 : 0.965;
        LongAssembler a(lk, tech=="ont" ? 22 : 28, ident);
        for (auto& f:fs) {
            FastqReader r(f); std::string s,h;
            while (r.next(s,&h)) {
                uint64_t hh=1469598103934665603ULL;
                for(char c:h) { hh^=(unsigned char)c; hh*=1099511628211ULL; }
                // Hash-sample reads so the overlap index remains bounded on
                // the large community libraries. The cap is also a useful
                // deterministic runtime bound.
                if ((a.reads.size()<10000 || (mix64(hh)&3ULL)==0) && a.reads.size()<160000) a.add_read(s);
                if (a.reads.size()>=160000) break;
            }
            if (a.reads.size()>=160000) break;
        }
        a.assemble(out);
    }
    return 0;
}
