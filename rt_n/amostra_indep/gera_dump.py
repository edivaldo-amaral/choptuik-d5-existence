"""Gera choptuik_dump.c = choptuik.c de n3_ga672 + modo 'AMOSTRA lista.txt', que recalcula as colunas pedidas EXATAMENTE como
INV_sector_parallelized / SHARP_INV_sector_parallelized (k = 1 parte de i vezes o resultado de k = 0 quando m >= 5 e n >= 15),
grava a testemunha f de cada uma em f_MODO_d_k_m_n.dat e imprime a mesma linha da producao em linhas.txt.
Nenhuma rotina de calculo e alterada (so se acrescentam uma chamada em main e uma funcao no fim)."""
import os, shutil, sys
AQUI = os.path.dirname(os.path.abspath(__file__)); FONTE = os.path.join(AQUI, '..', 'gothicA_n3', 'n3_ga672'); DEST = sys.argv[1]
os.makedirs(DEST, exist_ok=True)
for f in os.listdir(FONTE):
    if f.endswith(('.c', '.h')): shutil.copy(os.path.join(FONTE, f), DEST)
s = open(os.path.join(DEST, 'choptuik.c')).read()
marca = '\t// Read user instructions\n'; assert s.count(marca) == 1
s = s.replace(marca, marca + '\tif((argc==3)&&(strcmp(argv[1],"AMOSTRA")==0)) { AMOSTRA(argv[2]); return 0; }\n')
i = s.index('int main('); s = s[:i] + 'void AMOSTRA(const char*);\n' + s[i:]
def corpo(sharp):
    P = 'SHARP_' if sharp else ''; T = 'MultiField' if sharp else 'mu_MultiField'; nc = 2 if sharp else 4
    comp = 'x.comp' if sharp else 'x.mf.comp'
    gira = ''.join('Field_U_0_im_unit_if_m_bigger_1(%s+%d); ' % (comp, i) for i in range(nc))
    return '''
static void amostra_%(P)sINV(address pedido, FILE* saida)
{
	address ad = pedido; %(T)s x; int tem = 0; char nome[200];
	DyadicQ e,b; DyadicQ_alloc(&e,0,0); DyadicQ_alloc(&b,0,0);
	for(ad.k=0;ad.k<=pedido.k;ad.k++)
	{
		if(!IndexDOF_unit_vector_VBold%(S)s_valid_address(ad)) continue;
		if((tem==1)&&((ad.m<5)||(ad.n<15))) { %(T)s_free(&x); tem = 0; }
		if(tem==0) %(P)sINV(&x,1,&e,&b,ad);
		else { %(gira)s %(P)sINV(&x,0,&e,&b,ad); }
		tem = 1;
	}
	ad = pedido; assert(tem==1);
	sprintf(nome,"f_%(P)sINV_%%lu_%%lu_%%lu_%%lu.dat",ad.d,ad.k,ad.m,ad.n);
	FILE* g = fopen_write_nonexistent_file(nome); %(T)s_to_file(g,&x,'(',',',')'); assert(fclose(g)==0);
	#pragma omp critical (AMOSTRA_LINHAS)
	{
		FILE* f = saida;
		fprintf(f,"%(P)sINV %%lu_%%lu_%%lu_%%lu ",ad.d,ad.k,ad.m,ad.n);
		DyadicQ_to_file_cpct(f,&e," "); PRINT_LESS_EQUAL_THAN(&e,1,-16)
		DyadicQ_to_file_cpct(f,&b," "); PRINT_LESS_EQUAL_THAN_GOTHIC_A(&b,ad.m,ad.n)
		fprintf(f,"\\n"); fflush(f);
	}
	%(T)s_free(&x); DyadicQ_free(&e); DyadicQ_free(&b);
}
''' % dict(P=P, T=T, S='_SHARP' if sharp else '', gira=gira)
s += corpo(False) + corpo(True) + '''
void AMOSTRA(const char* lista)
{
	address v[200]; int sh[200]; int n=0,i,tem_inv=0,tem_sh=0; char modo[40];
	FILE* f = fopen_read_file(lista,"lista: MODO d k m n\\n");
	while(fscanf(f,"%39s %lu %lu %lu %lu",modo,&v[n].d,&v[n].k,&v[n].m,&v[n].n)==5)
	{ sh[n] = (strcmp(modo,"SHARP_INV")==0); if(sh[n]) tem_sh=1; else tem_inv=1; n++; assert(n<200); }
	fclose(f);
	if(tem_inv) { AUXINV_INNER_install_indices(); AUXINV_INNER_load(FILENAME_AUXINV_INNER); }
	if(tem_sh) { SHARP_AUXINV_INNER_install_indices(); SHARP_AUXINV_INNER_load(FILENAME_SHARP_AUXINV_INNER); }
	FILE* saida = fopen_write_nonexistent_file("linhas.txt");
	#pragma omp parallel for schedule(dynamic) default(shared)
	for(i=0;i<n;i++) { if(sh[i]) amostra_SHARP_INV(v[i],saida); else amostra_INV(v[i],saida); }
	assert(fclose(saida)==0);
}
'''
open(os.path.join(DEST, 'choptuik.c'), 'w').write(s)
