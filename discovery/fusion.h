/* Exact affine compression of a binary relation via an alternating BFS forest. */
static void affine_add(Mask *basis,Mask *base,int *found,Mask x){
    if(!*found){*base=x;*found=1;}else insert(basis,x^*base);
}
static int forest(State *s,int k,int l,const Word *sk,const Word *sl,
                  Mask *basis,Mask *base,long long *nforest){
    Word left[s->w[k]],right[s->w[l]];
    memcpy(left,sk,sizeof left);memcpy(right,sl,sizeof right);
    int queue[s->n[k]+s->n[l]],found=0;
    for(int w=0;w<s->w[k];w++)while(left[w]){
        int a=64*w+__builtin_ctzll(left[w]);left[w]&=left[w]-1;
        int head=0,tail=0;queue[tail++]=a;
        while(head<tail){int q=queue[head++];int onleft=q>=0;
            int x=onleft?q:~q,from=onleft?k:l,to=onleft?l:k;
            Word *unseen=onleft?right:left,*r=row(s,from,to,x);
            for(int z=0;z<s->w[to];z++){
                Word hit=unseen[z]&r[z];unseen[z]^=hit;
                while(hit){int y=64*z+__builtin_ctzll(hit);hit&=hit-1;
                    queue[tail++]=onleft?~y:y;
                    affine_add(basis,base,&found,s->t[from][x]^s->t[to][y]);
                    (*nforest)++;
                }
            }
        }
    }
    return found;
}
static void singleton_basis(State *s,int k,const Word *sk,Mask *basis,Mask *base){
    int found=0;
    for(int w=0;w<s->w[k];w++){Word z=sk[w];while(z){int a=64*w+__builtin_ctzll(z);z&=z-1;affine_add(basis,base,&found,s->t[k][a]);}}
    assert(found);
}
/* Three disjoint pairs, then one singleton, in increasing digit order. */
static int fused_partition(State *s,int i,int j,int a,int b,long long *nforest){
    int ks[7],n=0;for(int k=0;k<9;k++)if(k!=i&&k!=j)ks[n++]=k;
    Mask basis[81]={0},target=ALL^(s->t[i][a]|s->t[j][b]);
    for(int z=0;z<7;z+=2){int k=ks[z];Word sk[s->w[k]];
        Word *p=row(s,i,k,a),*q=row(s,j,k,b);for(int w=0;w<s->w[k];w++)sk[w]=p[w]&q[w];
        Mask base=0;
        if(z==6)singleton_basis(s,k,sk,basis,&base);
        else{int l=ks[z+1];Word sl[s->w[l]];p=row(s,i,l,a);q=row(s,j,l,b);for(int w=0;w<s->w[l];w++)sl[w]=p[w]&q[w];
            if(!forest(s,k,l,sk,sl,basis,&base,nforest))return 0;}
        target^=base;
    }
    return member(basis,target);
}
