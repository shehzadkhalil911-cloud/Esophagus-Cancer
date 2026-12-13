#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#define L 60
#define HS (1<<20)
typedef struct {char id[16]; char seq[L+1]; int strand;} P;
P *pr; int np=0; int *tab; 
static uint64_t h(const char*s){uint64_t x=1469598103934665603ULL;for(int i=0;i<L;i++){x^=(unsigned char)s[i];x*=1099511628211ULL;}return x;}
static void rc(const char*s,char*o){for(int i=0;i<L;i++){char c=s[L-1-i];o[i]=c=='A'?'T':c=='T'?'A':c=='C'?'G':c=='G'?'C':'N';}o[L]=0;}
int main(){
  pr=malloc(sizeof(P)*200000); tab=malloc(sizeof(int)*HS*4); for(int i=0;i<HS*4;i++)tab[i]=-1;
  FILE*f=fopen("probes.tsv","r"); char id[64],s[256];
  while(fscanf(f,"%63s %255s",id,s)==2){ if(strlen(s)!=L)continue;
    for(int k=0;k<2;k++){P*p=&pr[np]; strncpy(p->id,id,15); p->strand=k; if(k==0)strcpy(p->seq,s); else rc(s,p->seq);
      uint64_t x=h(p->seq)&(HS*4-1); while(tab[x]!=-1)x=(x+1)&(HS*4-1); tab[x]=np++;}}
  fclose(f); fprintf(stderr,"probes*2=%d\n",np);
  FILE*t=fopen("tx.fa","r"); FILE*o=fopen("hits.tsv","w"); char name[128]; 
  size_t cap=1<<24; char*seq=malloc(cap); 
  char*line=NULL; size_t ln=0; ssize_t r; name[0]=0; size_t sl=0;
  #define FLUSH if(name[0]){ for(size_t i=0;i+L<=sl;i++){ uint64_t x=h(seq+i)&(HS*4-1); while(tab[x]!=-1){P*p=&pr[tab[x]]; if(memcmp(p->seq,seq+i,L)==0) fprintf(o,"%s\t%s\t%d\t%zu\n",p->id,name,p->strand,i); x=(x+1)&(HS*4-1);} } }
  while((r=getline(&line,&ln,t))>0){ if(line[r-1]=='\n')line[--r]=0;
    if(line[0]=='>'){ FLUSH; strncpy(name,line+1,127); sl=0; }
    else { if(sl+r+1>cap){cap*=2;seq=realloc(seq,cap);} memcpy(seq+sl,line,r); sl+=r; } }
  FLUSH; fclose(o); return 0; }
