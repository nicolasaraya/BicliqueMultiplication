// Equivalence test of the portable optimizations: compares, on random inputs, the
// original products (Schoor heap, CSC, gather + sort) with the new ones
// (mult_gustavson, compute_intersections_csr, compute_intersections_stamp) and
// Biclique(intersections) against marks built with std::map.
// Build: make test_portable_equiv && ./test_portable_equiv | grep ^runs
#include "multiplicator_boolean.hpp"
#include <random>
#include <map>
#include <set>
#include <iostream>
static std::mt19937 rng;
static Matrix* randM(uint32_t n,double d){ auto*R=new csr_matrix(); R->row_ptr.push_back(0); std::uniform_real_distribution<double>U(0,1);
  for(uint32_t i=0;i<n;i++){size_t s=R->col_ind.size(); for(uint32_t j=0;j<n;j++) if(U(rng)<d) R->col_ind.push_back(j);
    if(R->col_ind.size()>s){R->row_id.push_back(i);R->row_ptr.push_back(R->col_ind.size());R->max_row=i;}}
  auto*M=new Matrix(); M->set_csr(R); return M;}
static Biclique* randB(uint32_t n,int nb,int ms){ auto*B=new Biclique(); std::map<uint32_t,std::vector<uint32_t>> mk;
  for(int b=0;b<nb;b++){std::set<uint32_t>S,C; int mm=std::min<int>(ms,n); int s=1+rng()%mm,c=1+rng()%mm; while((int)S.size()<s)S.insert(rng()%n); while((int)C.size()<c)C.insert(rng()%n);
    auto*x=new csr_biclique(); x->row_id->assign(S.begin(),S.end()); x->col_ind->assign(C.begin(),C.end()); for(auto r:S) mk[r].push_back(b); B->add_csr(x);}
  for(auto&p:mk) B->get_marks()->emplace_back(p.first,p.second); B->make_csc(); return B;}
static bool eqI(std::vector<Inters_Bicl>*a,std::vector<Inters_Bicl>*b,bool norm,int& rawdiff){
  if(a->size()!=b->size()) return false;
  for(size_t i=0;i<a->size();i++){ auto C=(*a)[i].C; if(C!=(*b)[i].C) rawdiff++;
    if(norm){std::sort(C.begin(),C.end()); C.erase(std::unique(C.begin(),C.end()),C.end());}
    if((*a)[i].S!=(*b)[i].S || C!=(*b)[i].C) return false;} return true;}
int main(){ int bad[5]={0}, raw[5]={0}, runs=0; long unsorted=0,dups=0;
  for(int seed=0;seed<400;seed++){ rng.seed(seed); uint32_t n=20+rng()%200; double d=(10+rng()%60)/1000.0;
    Matrix* A=randM(n,d); Biclique* b=randB(n,1+rng()%30,15); Biclique* b2=randB(n,1+rng()%30,15);
    A->make_csc(); auto* cs=A->get_csr();
    auto* m1=mult(A->get_csc(),cs); auto* m2=mult_gustavson(cs,cs);
    if(m1->row_id!=m2->row_id||m1->row_ptr!=m2->row_ptr||m1->col_ind!=m2->col_ind) bad[0]++;
    if(!eqI(compute_intersections(A->get_csc(),b),compute_intersections_csr(cs,b),false,raw[1])) bad[1]++;
    if(!eqI(compute_intersections(b,cs),compute_intersections_stamp(b,cs),false,raw[2])) bad[2]++;
    {auto*o=compute_intersections(b2,b); for(auto&p:*o){ auto C=p.C; bool srt=std::is_sorted(C.begin(),C.end()); std::sort(C.begin(),C.end()); bool dup=std::adjacent_find(C.begin(),C.end())!=C.end(); unsorted+=!srt; dups+=dup; } if(!eqI(o,compute_intersections_stamp(b2,b),true,raw[3])) bad[3]++;}
    // Biclique(inters): marks must equal a std::map build
    auto* I=compute_intersections_stamp(b2,b); std::map<uint32_t,std::vector<uint32_t>> mk; std::vector<std::pair<std::vector<uint32_t>,std::vector<uint32_t>>> ex; uint32_t k=0;
    for(auto&p:*I){ if(p.S.empty()||p.C.empty()) continue; ex.push_back({p.S,p.C}); for(auto r:p.S) mk[r].push_back(k); k++; }
    Biclique BB(I); bool ok = BB.get_csr()->size()==ex.size() && BB.get_marks()->size()==mk.size();
    if(ok){ size_t q=0; for(auto&p:mk){ auto&m=(*BB.get_marks())[q++]; ok&= m.first==p.first && m.second==p.second; }
      for(size_t l=0;l<ex.size();l++) ok&= *(*BB.get_csr())[l]->row_id==ex[l].first && *(*BB.get_csr())[l]->col_ind==ex[l].second; }
    if(!ok) bad[4]++; runs++; }
  std::cout<<"runs "<<runs<<" | AxA bad "<<bad[0]<<" | Axb bad "<<bad[1]<<" | bxA bad "<<bad[2]<<" | bxb bad(normalized) "<<bad[3]<<" raw C diffs "<<raw[3]<<" | Biclique(inters) bad "<<bad[4]<<" | orig bxb C unsorted "<<unsorted<<" with dups "<<dups<<"\n"; }
