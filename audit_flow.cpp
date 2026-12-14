#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <unordered_map>
#include <vector>
using I=int64_t;
using W=uint64_t;
constexpr int terms=7, innerSize=19, outerSize=18, slots=1<<19;
struct Projection{
 std::array<std::array<W,256>,5> lut{};
 explicit Projection(const std::vector<int>& positions){
   for(int i=0;i<(int)positions.size();++i){
     int j=positions[i];
     for(int x=0;x<256;++x)if(x&(1<<(j%8)))lut[j/8][x]|=W(1)<<i;
   }
 }
 W operator()(W w)const{return lut[0][w&255]|lut[1][(w>>8)&255]|lut[2][(w>>16)&255]|lut[3][(w>>24)&255]|lut[4][(w>>32)&255];}
};
struct Potential{
 std::vector<Projection> oriented;
 std::vector<std::vector<int>> positions;
 std::unordered_map<W,I> weight;
 I lower=0,upper=0;
 I eval(W w)const{
   I r=0;
   for(int i=0;i<24;i++){auto it=weight.find(oriented[i](w));if(it!=weight.end())r+=(i%2?-1:1)*it->second;}
   return r;
 }
};
struct PriceTable{
 std::vector<std::vector<I>> lv;
 std::vector<int> ipos,opos;
 std::vector<W> innerPrefix;
 int outerCount=0;
 void build(const std::vector<I>& full,const std::vector<int>& places,const std::vector<int>& inner,const std::vector<int>& outer){
   std::vector<int> order;
   auto add=[&](const std::vector<int>& seq,std::vector<int>& pos){
     for(int j=0;j<(int)seq.size();j++){
       auto q=std::find(places.begin(),places.end(),seq[j]);if(q!=places.end()){order.push_back(q-places.begin());pos.push_back(j);}
     }
   };
   add(inner,ipos);add(outer,opos);outerCount=opos.size();
   lv.resize(outerCount+1);lv[outerCount].resize(slots);
   for(int word=0;word<slots;word++){
     int key=0;for(int j:order)key=key*2+((word>>j)&1);
     lv[outerCount][key]=full[word];
   }
   for(int k=outerCount;k>0;k--){
     const auto &src=lv[k];auto &to=lv[k-1];to.resize(src.size()/2);
     for(size_t j=0;j<to.size();j++)to[j]=std::min(src[2*j],src[2*j+1]);
   }
   innerPrefix.resize(slots);
   for(int w=0;w<slots;w++){
     W val=0;for(int j:ipos)val=2*val+((w>>j)&1);innerPrefix[w]=val;
   }
 }
};
struct Checker{
 I scale,cut,bound,minFound=std::numeric_limits<I>::max();
 W seen=0, centers=0;
 std::vector<int> inner,outer;
 std::vector<W> rules,innerRules;
 std::vector<Potential> pots;
 std::array<PriceTable,terms> tabs;
 std::array<std::vector<I>,terms> original;
 std::vector<Projection> point;
 std::ofstream output;
 std::array<std::vector<std::pair<int,int>>,outerSize> changed;
 std::array<int,terms> key{};
 void traverse(int pos,I floor,W word){
   if(floor>=cut)return;
   if(pos==outerSize){
     for(W clause:rules)if(!(word&clause))return;
     I actual=floor;for(auto &p:pots)actual+=p.eval(word);
     minFound=std::min(minFound,actual);seen++;
     if(output.is_open())output.write(reinterpret_cast<const char*>(&word),sizeof(word));
     if(actual<bound){std::cerr<<"counterexample "<<word<<" energy "<<actual<<" expected "<<bound<<"\n";throw std::runtime_error("bound fails");}
     return;
   }
   I delta[2]={0,0};
   for(auto [t,k]:changed[pos]){
     auto &v=tabs[t].lv;int parent=key[t];
     for(int b:{0,1})delta[b]+=v[k+1][2*parent+b]-v[k][parent];
   }
   for(int b:{0,1}){
     for(auto [t,k]:changed[pos])key[t]=2*key[t]+b;
     traverse(pos+1,floor+delta[b],word|(W(b)<<outer[pos]));
     for(auto [t,k]:changed[pos])key[t]/=2;
   }
 }
 void run(std::istream& input,const char* path,const char* dump){
   if(dump){
     output.exceptions(std::ios::badbit | std::ios::failbit);
     output.open(dump,std::ios::binary);
   }
   int c;input>>scale>>c;std::vector<std::vector<int>> local(terms,std::vector<int>(innerSize));
   for(auto &v:local)for(int &j:v)input>>j;inner=local.at(c);
   int nr;input>>nr;rules.resize(nr);for(W &v:rules)input>>v;
   W im=0;for(int j:inner)im|=W(1)<<j;
   for(W r:rules)if(!(r&~im))innerRules.push_back(r);
   for(int j=0;j<37;j++)if(!(im&(W(1)<<j)))outer.push_back(j);
   // The outer ring is assigned in reverse order of the search producer.
   std::reverse(outer.begin(),outer.end());
   int groups,sparse;input>>cut>>bound>>groups>>sparse;pots.resize(groups);I high=cut;
   for(auto &p:pots){
     int size;input>>size;
     for(int g=0;g<24;g++){std::vector<int> v(size);for(int &j:v)input>>j;p.oriented.emplace_back(v);p.positions.push_back(v);}
     int n;input>>n;
     for(int i=0;i<n;i++){W w;I v;input>>w>>v;p.weight.emplace(w,v);p.lower=std::min(p.lower,v);p.upper=std::max(p.upper,v);}
     high-=12*(p.upper-p.lower);
   }
   if(!input||(!sparse&&high<bound))throw std::runtime_error("invalid high-energy certificate");
   std::ifstream data(path,std::ios::binary);std::vector<I> tab(slots);
   for(int t=0;t<terms;t++){
     data.read(reinterpret_cast<char*>(tab.data()),tab.size()*sizeof(I));if(!data)throw std::runtime_error("short table");
     if(sparse){point.emplace_back(local[t]);original[t]=tab;}
     tabs[t].build(tab,local[t],inner,outer);auto &v=tabs[t].opos;
     for(int k=0;k<(int)v.size();k++)changed[v[k]].push_back({t,k});
   }
   for(int mask=0;mask<slots;mask++){
     W word=0;for(int i=0;i<innerSize;i++)if(mask&(1<<i))word|=W(1)<<inner[i];
     bool ok=true;for(W r:innerRules)if(!(r&word)){ok=false;break;}if(!ok)continue;
     I floor=0;
     for(int t=0;t<terms;t++){key[t]=tabs[t].innerPrefix[mask];floor+=tabs[t].lv[0][key[t]];}
     if(floor<cut){centers++;traverse(0,floor,word);}
   }
   if(sparse){
     if(cut<bound)throw std::runtime_error("coarse threshold too small");
     for(auto &p:pots)for(auto [symbol,coef]:p.weight){
       for(int j=(coef>0?1:0);j<24;j+=2){
         auto &pos=p.positions[j];W w=0,mask=0;
         for(int k=0;k<(int)pos.size();k++){mask|=W(1)<<pos[k];if((symbol>>k)&1)w|=W(1)<<pos[k];}
         W free=((W(1)<<37)-1)^mask,delta=free;
         for(;;){
           W v=w|delta;bool ok=true;for(auto r:rules)if(!(r&v)){ok=false;break;}
           if(ok){
             I actual=0;for(int h=0;h<terms;h++)actual+=original[h][point[h](v)];for(auto &a:pots)actual+=a.eval(v);
             if(actual<bound){std::cerr<<"sparse counterexample "<<v<<" value "<<actual<<" bound "<<bound<<"\n";throw std::runtime_error("failed sparse proof");}
             minFound=std::min(minFound,actual);
           }
           if(!delta)break;delta=(delta-1)&free;
         }
       }
     }
     high=cut;
   }
   if(dump)output.close();
   std::cout<<"PASS all 2^37 patches, central branches "<<centers<<", legal low patterns "<<seen<<", minimum corrected low energy "<<minFound<<", high guarantee "<<high<<", bound "<<bound<<"/"<<scale<<std::endl;
 }
};
int main(int argc,char**argv){if(argc!=2&&argc!=3)return 1;Checker c;c.run(std::cin,argv[1],argc==3?argv[2]:nullptr);}
