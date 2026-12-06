#include <gmp.h>
#include <cstring>
#include <iostream>
#include "fplll_wrapper.h"
#ifdef _WIN32
#include <windows.h>
#endif
int main(int argc,char** argv){
#ifdef _WIN32
  SetErrorMode(SEM_FAILCRITICALERRORS|SEM_NOGPFAULTERRORBOX);
#endif
  // A wide matrix exercises column projection as well as the unprojected path.
  mpz_t entries[2][8];mpz_t* rows[2]={entries[0],entries[1]};
  for(auto& row:entries)for(auto& x:row)mpz_init(x);
  const unsigned long values[2][8]={{127,32,13,9,5,3,2,1},{47,16,9,2,3,2,1,0}};
  for(int i=0;i<2;++i)for(int j=0;j<8;++j)mpz_set_ui(entries[i][j],values[i][j]);
  LLLReduce(rows,2,8,0);
  // The last column is excluded by factor-2 projection. It must still be checked.
  if(argc>1&&std::strcmp(argv[1],"corrupt")==0)mpz_add_ui(entries[0][7],entries[0][7],1);
  VerifyLLLRow(rows[0],0,2,8);VerifyLLLRow(rows[1],1,2,8);
  for(auto& row:entries)for(auto& x:row)mpz_clear(x);
  std::cout<<"Every used row is an exact integer combination.\n";return 0;
}
