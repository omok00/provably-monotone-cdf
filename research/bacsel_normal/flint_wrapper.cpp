// BaCSeL LLL interface, implemented through FLINT with an exact basis check.
// GPL-2.0-or-later; this research adapter is separate from the runtime library.
#include <gmp.h>
#include <flint/fmpz.h>
#include <flint/fmpz_mat.h>
#include <flint/fmpz_lll.h>
#include <cstdio>
#include <cstdlib>
#include "mat.h"
#include "delta_eta.h"

void LLLReduce(mpz_t** b,int rows,int cols,int){
  fmpz_mat_t a,old,u,product;fmpz_mat_init(a,rows,cols);fmpz_mat_init(u,rows,rows);
  fmpz_mat_init(old,rows,cols);fmpz_mat_init(product,rows,cols);fmpz_mat_one(u);
  for(int i=0;i<rows;++i)for(int j=0;j<cols;++j)fmpz_set_mpz(fmpz_mat_entry(a,i,j),b[i][j]);
  fmpz_mat_set(old,a);fmpz_lll_t context;fmpz_lll_context_init(context,DELTA,ETA,Z_BASIS,EXACT);
  fmpz_lll(a,u,context);fmpz_mat_mul(product,u,old);fmpz_t det;fmpz_init(det);
  fmpz_mat_det(det,u);
  if(!fmpz_mat_equal(product,a)||!fmpz_is_pm1(det)){
    std::fprintf(stderr,"FLINT basis invariant failed\n");std::abort();
  }
  for(int i=0;i<rows;++i)for(int j=0;j<cols;++j)fmpz_get_mpz(b[i][j],fmpz_mat_entry(a,i,j));
  fmpz_clear(det);fmpz_mat_clear(a);fmpz_mat_clear(old);fmpz_mat_clear(u);fmpz_mat_clear(product);
}
