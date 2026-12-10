/* Exact cost-optimal bounded-depth training policy; see optimize.py. */
static void meta_select(const unsigned *f,unsigned *delay,unsigned *cap){(void)f;if(f[0]<=59){if(f[5]<=40){*delay=16;*cap=8;}else{*delay=0;*cap=8;}}else{if(f[3]<=30){*delay=64;*cap=8;}else{*delay=16;*cap=8;}}}
