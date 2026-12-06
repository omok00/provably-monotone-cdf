// GPL-2.0-or-later. On-demand FULL-row reconstruction for the SLZ caller.
// Every row must be prepared before its norm is read and verified before use.
#include <gmp.h>
#include <flint/fmpz.h>
#include <flint/fmpz_mat.h>
#include <flint/fmpz_lll.h>
#include <cstdio>
#include <cstdlib>
#include <algorithm>
#include <vector>
#include "mat.h"
#include "delta_eta.h"
namespace {
struct Witness {
  fmpz_mat_t old,u,reduced;
  int rows=0,cols=0;
  bool ready=false;
  std::vector<unsigned char> prepared;
  Witness(){fmpz_mat_init(old,0,0);fmpz_mat_init(u,0,0);fmpz_mat_init(reduced,0,0);}
  ~Witness(){fmpz_mat_clear(old);fmpz_mat_clear(u);fmpz_mat_clear(reduced);}
  void reset(int r,int c){
    if(r!=rows||c!=cols){
      fmpz_mat_clear(old);fmpz_mat_clear(u);fmpz_mat_clear(reduced);
      fmpz_mat_init(old,r,c);fmpz_mat_init(u,r,r);fmpz_mat_init(reduced,r,c);rows=r;cols=c;
    }
    ready=false;prepared.assign(rows,0);
  }
};
thread_local Witness witness;
[[noreturn]] void fail(){std::fprintf(stderr,"Used LLL row failed exact integer-combination check\n");std::abort();}
void check(int index,int rows,int cols){
  const auto& w=witness;
  if(!w.ready||rows!=w.rows||cols!=w.cols||index<0||index>=rows)fail();
}
}
void LLLReduce(mpz_t** b,int rows,int cols,int){
  auto& w=witness;w.reset(rows,cols);
  for(int i=0;i<rows;++i)for(int j=0;j<cols;++j)fmpz_set_mpz(fmpz_mat_entry(w.old,i,j),b[i][j]);
  fmpz_mat_set(w.reduced,w.old);fmpz_mat_one(w.u);
  fmpz_lll_t context;fmpz_lll_context_init(context,DELTA,ETA,Z_BASIS,APPROX);
#ifdef PROJECT_FACTOR
  const int keep=std::min(cols,std::max(rows,PROJECT_FACTOR*rows));
  if(keep<cols){
    std::vector<int> indices(cols);std::vector<flint_bitcnt_t> heights(cols,0);
    for(int j=0;j<cols;++j){indices[j]=j;for(int i=0;i<rows;++i)heights[j]=std::max(heights[j],fmpz_bits(fmpz_mat_entry(w.old,i,j)));}
    std::stable_sort(indices.begin(),indices.end(),[&](int a,int b){return heights[a]>heights[b];});
    fmpz_mat_t projected;fmpz_mat_init(projected,rows,keep);
    auto reset=[&](){
      for(int i=0;i<rows;++i)for(int j=0;j<keep;++j)fmpz_set(fmpz_mat_entry(projected,i,j),fmpz_mat_entry(w.old,i,indices[j]));
      fmpz_mat_one(w.u);
    };
    reset();
    if(fmpz_lll_d_heuristic(projected,w.u,context)<0){reset();fmpz_lll(projected,w.u,context);}
    fmpz_mat_clear(projected);
  }else{
#endif
#ifdef RAW_LLL
    if(fmpz_lll_d_heuristic(w.reduced,w.u,context)<0){
      fmpz_mat_set(w.reduced,w.old);fmpz_mat_one(w.u);fmpz_lll(w.reduced,w.u,context);
    }
#else
    fmpz_lll(w.reduced,w.u,context);
#endif
#ifdef PROJECT_FACTOR
  }
#endif
  // A and U are immutable until the next call. No output row is readable yet.
  w.ready=true;
}
void PrepareLLLRow(mpz_t* row,int index,int rows,int cols){
  check(index,rows,cols);
  auto& w=witness;
  if(w.prepared[index])return;
  fmpz_mat_t urow,result;
  fmpz_mat_window_init(urow,w.u,index,0,index+1,rows);
  fmpz_mat_window_init(result,w.reduced,index,0,index+1,cols);
  // Use FLINT's optimized complete matrix product for this one row.
  fmpz_mat_mul(result,urow,w.old);
  for(int j=0;j<cols;++j)fmpz_get_mpz(row[j],fmpz_mat_entry(result,0,j));
  fmpz_mat_window_clear(result);fmpz_mat_window_clear(urow);
  w.prepared[index]=1;
}
void VerifyLLLRow(mpz_t* row,int index,int rows,int cols){
  check(index,rows,cols);
  const auto& w=witness;
  if(!w.prepared[index])fail();
  fmpz_t sum,claimed;fmpz_init(sum);fmpz_init(claimed);
  for(int j=0;j<cols;++j){
    fmpz_zero(sum);
    for(int k=0;k<rows;++k)fmpz_addmul(sum,fmpz_mat_entry(w.u,index,k),fmpz_mat_entry(w.old,k,j));
    fmpz_set_mpz(claimed,row[j]);if(!fmpz_equal(sum,claimed))fail();
  }
  fmpz_clear(sum);fmpz_clear(claimed);
}
int PreparedLLLRows(){
  return std::count(witness.prepared.begin(),witness.prepared.end(),1);
}
