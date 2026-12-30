// Enumerate 48^4 labelled block placements exactly. Compile with nvcc -O3.
#include <cuda_runtime.h>
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <chrono>
#include <numeric>
#define CHECK(call) do {cudaError_t e=(call); if(e!=cudaSuccess){fprintf(stderr,"%s\n",cudaGetErrorString(e)); exit(2);}} while(0)
__constant__ int perms[96];
__global__ void counts(unsigned *hist,int count){
 int x=blockIdx.x*blockDim.x+threadIdx.x;
 if(x>=count)return;
 int g[16];
 for(int j=0;j<16;j++)g[j]=j;
 for(int i=0;i<4;i++){
  int p=x%24; x/=24;
  int c=x%2; x/=2;
  for(int t=0;t<4;t++)for(int k=0;k<4;k++){
    int re=0,im=0;
    for(int a=0;a<4;a++){
     int u=a/2,v=a%2;
     int e=(k*perms[4*p+a]+2*(u*(t/2)+v*(t%2))+c*u)&3;
     re+=(e==0)-(e==2); im+=(e==1)-(e==3);
    }
    if(re||im){
      int lo=g[i*4+t],hi=g[4*k+i];
      if(lo!=hi)for(int j=0;j<16;j++)if(g[j]==hi)g[j]=lo;
    }
  }
 }
 int s=0,f=0;
 for(int j=0;j<16;j++)if(g[j]==j){
   ++s; bool frozen=false;
   for(int a=0;a<4;a++)if(g[a]==j||g[4*a]==j)frozen=true;
   if(!frozen)++f;
 }
 atomicAdd(hist+s*17+f,1u);
}
int main(){
 int a[]={0,1,2,3},p[96],n=0;
 do{for(int x:a)p[n++]=x;}while(std::next_permutation(a,a+4));
 const int count=48*48*48*48, blocks=(count+127)/128;
 unsigned h[289]={},*d; cudaDeviceProp prop;
 CHECK(cudaGetDeviceProperties(&prop,0)); CHECK(cudaMemcpyToSymbol(perms,p,sizeof p));
 CHECK(cudaMalloc(&d,sizeof h)); CHECK(cudaMemset(d,0,sizeof h));
 auto start=std::chrono::steady_clock::now();
 counts<<<blocks,128>>>(d,count); CHECK(cudaGetLastError()); CHECK(cudaDeviceSynchronize());
 double sec=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
 CHECK(cudaMemcpy(h,d,sizeof h,cudaMemcpyDeviceToHost)); CHECK(cudaFree(d));
 printf("backend=cuda fallback=false device=%s compute=%d.%d runtime=%d cases=%d blocks=%d threads=128 seconds=%.6f\n",prop.name,prop.major,prop.minor,CUDART_VERSION,count,blocks,sec);
 printf("all dephased multiplicity\n");
 for(int i=0;i<289;i++)if(h[i])printf("%d %d %u\n",i/17,i%17,h[i]);
 return std::accumulate(h,h+289,0u)==count ? 0:1;
}

