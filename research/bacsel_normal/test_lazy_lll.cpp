#include <gmp.h>
#include <cstring>
#include <iostream>
#include <stdexcept>
#include "fplll_wrapper.h"
#ifdef _WIN32
#include <windows.h>
#endif
int main(int argc,char** argv){
#ifdef _WIN32
  SetErrorMode(SEM_FAILCRITICALERRORS|SEM_NOGPFAULTERRORBOX);
#endif
  const char* mode=argc>1?argv[1]:"good";
  mpz_t entries[2][8];mpz_t* rows[2]={entries[0],entries[1]};
  for(auto& row:entries)for(auto& x:row)mpz_init(x);
  const unsigned long values[2][8]={{127,32,13,9,5,3,2,1},{47,16,9,2,3,2,1,0}};
  for(int i=0;i<2;++i)for(int j=0;j<8;++j)mpz_set_ui(entries[i][j],values[i][j]);
  LLLReduce(rows,2,8,0);
  if(PreparedLLLRows()!=0)throw std::runtime_error("unexpected eager reconstruction");
  if(!std::strcmp(mode,"unprepared"))VerifyLLLRow(rows[0],0,2,8);
  if(!std::strcmp(mode,"dimension"))PrepareLLLRow(rows[0],0,3,8);
  if(!std::strcmp(mode,"index"))PrepareLLLRow(rows[0],2,2,8);
  PrepareLLLRow(rows[0],0,2,8);PrepareLLLRow(rows[0],0,2,8);
  if(PreparedLLLRows()!=1)throw std::runtime_error("cache did not preserve a single prepared row");
  if(!std::strcmp(mode,"corrupt")||!std::strcmp(mode,"cache-corrupt"))mpz_add_ui(entries[0][7],entries[0][7],1);
  if(!std::strcmp(mode,"cache-corrupt"))PrepareLLLRow(rows[0],0,2,8);
  VerifyLLLRow(rows[0],0,2,8);
  PrepareLLLRow(rows[1],1,2,8);VerifyLLLRow(rows[1],1,2,8);
  if(PreparedLLLRows()!=2)throw std::runtime_error("second row was not reconstructed");
  if(!std::strcmp(mode,"epoch")){
    LLLReduce(rows,2,8,0);
    if(PreparedLLLRows()!=0)throw std::runtime_error("stale cache flags survived a new matrix");
    VerifyLLLRow(rows[0],0,2,8);
  }
  // keep==cols: the unprojected reduction also follows the same row contract.
  if(!std::strcmp(mode,"unprojected")){
    LLLReduce(rows,2,2,0);
    for(int i=0;i<2;++i){PrepareLLLRow(rows[i],i,2,2);VerifyLLLRow(rows[i],i,2,2);}
  }
  for(auto& row:entries)for(auto& x:row)mpz_clear(x);
  std::cout<<"Lazy rows retain the complete exact integer-combination checks.\n";
}
