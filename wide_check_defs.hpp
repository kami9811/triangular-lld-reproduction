// Independent integer bit masks for the exhaustive multi-stage certificate checker.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>
using W=unsigned __int128;using I=int64_t;
struct WordHash{
 size_t operator()(W v)const{return uint64_t(v)^(uint64_t(v>>64)*UINT64_C(0x9E3779B97F4A7C15));}
};
W word_in(){
 std::string v;if(!(std::cin>>v)||v.empty())throw std::runtime_error("missing word");
 W w=0;for(char c:v){if(c<'0'||c>'9')throw std::runtime_error("invalid word");w=w*10+c-'0';}return w;
}
struct Mask{
 std::vector<int> p;std::array<std::array<W,256>,16> groups{};int length=0;
 void load(int n){
    p.resize(n);for(int j=0;j<n;j++){int x;std::cin>>x;if(x<0||x>=128)throw std::runtime_error("site out of range");p[j]=x;
    length=std::max(length,1+x/8);
    for(int i=0;i<256;i++)if((i>>(x%8))&1)groups[x/8][i]|=W(1)<<j;}
 }
 W extract(W code)const{
    W w=0;for(int i=0;i<length;i++){w|=groups[i][(uint64_t)code&255];code>>=8;}return w;
 }
 W plant(W x)const{W w=0;for(int j=0;j<(int)p.size();j++)if((x>>j)&1)w|=W(1)<<p[j];return w;}
 W all()const{W w=0;for(int j:p)w|=W(1)<<j;return w;}
};

