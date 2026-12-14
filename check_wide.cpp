#include "wide_check_defs.hpp"
#include <unordered_set>
using Dict=std::unordered_map<W,I,WordHash>;
struct Stage{
 int size=0; I cutoff=0,clamp=0;
 Stage *prev=nullptr;
 std::vector<Mask> sub,group,flux;
 std::vector<W> clauses;
 std::vector<I> primitive;
 Dict weights,low,memo;
 bool valid(W w)const{for(W clause:clauses)if(!(w&clause))return false;return true;}
 void load(){
    int count,width,nsym,nr,nc,fw,nv;std::cin>>size>>count>>width;
    sub.resize(count);for(auto &m:sub)m.load(width);
    std::cin>>nsym;group.resize(nsym);for(auto &g:group)g.load(size);
    std::cin>>nr;clauses.resize(nr);for(auto &q:clauses)q=word_in();
    std::cin>>nc>>fw;flux.resize(2*nc);for(auto &m:flux)m.load(fw);
    std::cin>>nv;for(int k=0;k<nv;k++){W w=word_in();I v;std::cin>>v;weights[w]=v;}
    std::cin>>cutoff>>clamp;if(!std::cin)throw std::runtime_error("invalid stage input");
 }
 I correction(W w){
    I val=0;for(size_t j=0;j<flux.size();j++){auto it=weights.find(flux[j].extract(w));if(it!=weights.end())val+=(j&1?-1:1)*it->second;}
    return val;
 }
 I exact(W w){
    auto it=low.find(w);if(it!=low.end())return it->second;
    auto c=memo.find(w);if(c!=memo.end())return c->second;
    I s=correction(w);
    if(!prev){
       for(size_t i=0;i<sub.size();i++)s+=primitive[(i<<19)+sub[i].extract(w)];
    }else{
       for(auto &m:sub)s+=std::min(clamp,prev->exact(m.extract(w)));
    }
    if(memo.size()<600000)memo[w]=s;return s;
 }
 template<class F>void expand(W word,const Mask&m,F action){
    W core=m.plant(word),free=((W(1)<<size)-1)^m.all();
    for(W v=free;;v=(v-1)&free){action(core|v);if(v==0)break;}
 }
 void examine(W w){
    if(!valid(w))return;
    I x;
    if(!prev)x=exact(w);
    else{
       I c=correction(w),estimate=c;
       for(auto &m:sub){auto it=prev->low.find(m.extract(w));estimate+=std::min(clamp,it==prev->low.end()?prev->cutoff:it->second);}
       if(estimate>=cutoff)return;
       x=c;for(auto &m:sub)x+=std::min(clamp,prev->exact(m.extract(w)));
    }
    if(x<cutoff){
       for(auto &g:group){W z=g.extract(w);auto r=low.emplace(z,x);if(!r.second&&r.first->second!=x)throw std::runtime_error("inconsistent symmetry image energy");}
    }
 }
 void scan(const char* raw, uint64_t expected){
    if(prev){
       if((I)sub.size()*std::min(clamp,prev->cutoff)<cutoff)throw std::runtime_error("incomplete price frontier");
       for(auto [w,x]:prev->low)expand(w,sub[0],[&](W a){examine(a);});
    }else{
       std::ifstream input(raw,std::ios::binary);if(!input)throw std::runtime_error("missing raw binary words");
       std::unordered_set<uint64_t> seen;
       for(uint64_t i=0;i<expected;++i){
          uint64_t w;
          if(!input.read(reinterpret_cast<char*>(&w),sizeof(w)))
             throw std::runtime_error("incomplete seed stream");
          if(w >> 37)throw std::runtime_error("seed outside 37-bit range");
          if(!seen.insert(w).second)throw std::runtime_error("duplicate seed word");
          if(!valid(W(w)))throw std::runtime_error("illegal seed word");
          examine(W(w));
       }
       if(input.peek()!=std::char_traits<char>::eof() || input.bad())
          throw std::runtime_error("extra or unreadable seed data");
    }
    for(auto [k,v]:weights){
       const auto &m=flux.at(v>0?1:0);expand(k,m,[&](W a){examine(a);});
    }
    I best=cutoff;for(auto [w,x]:low)best=std::min(best,x);
    std::cout<<"stage "<<size<<", cutoff "<<cutoff<<", complete legal low words "<<low.size()<<", least "<<best<<std::endl;
 }
};
int main(int argc,char**argv)try{
 if(argc!=3 && argc!=4)return 1;int n;
 uint64_t expected;
 if(!(std::cin>>n>>expected) || n<=0 || expected>(UINT64_C(1)<<37))
    throw std::runtime_error("invalid stage or seed count");
 std::vector<Stage> stages(n);
 for(int j=0;j<n;j++){
    auto &s=stages[j];s.load();
    if(j)s.prev=&stages[j-1];else{
       std::ifstream b(argv[1],std::ios::binary);s.primitive.resize(s.sub.size()*(1<<19));b.read(reinterpret_cast<char*>(s.primitive.data()),s.primitive.size()*sizeof(I));if(!b)throw std::runtime_error("invalid coefficient tables");
    }
 }
 for(auto &s:stages)s.scan(argv[2],expected);
 if(argc==4){
   auto &last=stages.back();std::ofstream out(argv[3],std::ios::binary);
   for(auto [word,energy]:last.low){
     if(energy!=last.cutoff-1)throw std::runtime_error("energy below target");
     uint64_t parts[2]={uint64_t(word),uint64_t(word>>64)};
     out.write(reinterpret_cast<const char*>(parts),sizeof(parts));
   }
   out.close();
   if(!out)throw std::runtime_error("cannot write tight words");
 }else if(!stages.back().low.empty())throw std::runtime_error("claimed unrestricted lower bound has a counterexample");
 std::cout<<"PASS all stages with independent exhaustive integer checker"<<std::endl;
}catch(const std::exception& e){
 std::cerr<<e.what()<<std::endl;return 2;
}
