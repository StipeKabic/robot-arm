// Direct sparse Cholesky (Apple Accelerate). argv: in out. in: int64 n,nnz,nrhs; int64 colptr[n+1]; int32 row[nnz]; double val[nnz] (lower CSC); double rhs[n*nrhs] (column major)
#include <Accelerate/Accelerate.h>
#include <cstdio>
#include <vector>
int main(int c, char** a){ FILE* f=fopen(a[1],"rb"); int64_t h[3]; fread(h,8,3,f); std::vector<long> cp(h[0]+1); std::vector<int> r(h[1]); std::vector<double> v(h[1]),b(h[0]*h[2]); fread(cp.data(),8,cp.size(),f); fread(r.data(),4,r.size(),f); fread(v.data(),8,v.size(),f); fread(b.data(),8,b.size(),f); fclose(f);
  SparseAttributes_t at{}; at.kind=SparseSymmetric; at.triangle=SparseLowerTriangle; SparseMatrixStructure s{(int)h[0],(int)h[0],cp.data(),r.data(),at,1}; SparseMatrix_Double A{s,v.data()};
  auto F=SparseFactor(SparseFactorizationCholesky,A); if(F.status!=SparseStatusOK){fprintf(stderr,"factor status %d\n",F.status); return 2;}
  DenseMatrix_Double B{(int)h[0],(int)h[2],(int)h[0],{},b.data()}; SparseSolve(F,B); f=fopen(a[2],"wb"); fwrite(b.data(),8,b.size(),f); fclose(f); }
