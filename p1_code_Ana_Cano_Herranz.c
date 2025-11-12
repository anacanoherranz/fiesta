#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#define NormRANu (2.3283063671E-10F)
#define PI 3.141592653589793
#define T 100000
#define N 1000
//#define phi 0.05
#define sigma 1
//#define L 30
#define kb 1

unsigned int irr[256];
unsigned int ir1;
unsigned char ind_ran,ig1,ig2,ig3;

void ini_ran(int SEMILLA);
double Random(void);
int accept(double x1, double x2, double y1, double y2, double phi);
void conf_ini(double pos_x[N], double pos_y[N], double phi);
void try(int p, double delta, double pos_t_x[N], double pos_t_y[N],double pos_msd_x[N], double pos_msd_y[N], double phi);
void guardar_fichero(double *x, double *y, const char *nombre, int n);
void guardar_datos(double pos_x[N][T], double pos_y[N][T]);
double msd(double *data_ox, double *data_oy,double *data_tx, double *data_ty);
void conf_triang(double pos_ini_x[N], double pos_ini_y[N], double phi);
void try_g( int p, double delta, double pos_t_x[N], double pos_t_y[N], double phi, double g, int *n_aceptado, int *n_total);
int accept_wall(double x, double y, double phi);
int accept_g(double x1, double x2, double y1, double y2, double phi);
void conf_g(double pos_ini_x[N], double pos_ini_y[N], double phi, double g);
void conf_ini_pbc(double pos_ini_x[N],double pos_ini_y[N], double phi);
void confs(double phi, double vars[T]);

int main(){
    double pos_ini_x[N], pos_ini_y[N];
    double pos_t_x[N],pos_t_y[N];
    double phi, g;
    double vars[T], sum[T];

    printf("hola \n");

    ini_ran(12345678);

    
    phi=0.05;
    for(int i=0;i<5;i++){
        confs(phi,vars);
        for(int j=0; j<T; j++){
            sum[j]=sum[j]+vars[j];
        }
    }

    for(int i=0;i<T;i++){
        sum[i]=sum[i]/5.0;
    }

    guardar_fichero(sum,sum,"msd_6",T);
    



    phi=0.05;
    conf_triang(pos_ini_x, pos_ini_y, phi);
    phi=0.2;
    conf_triang(pos_ini_x, pos_ini_y, phi);
    phi=0.5;
    conf_triang(pos_ini_x, pos_ini_y, phi);


    phi=0.05;
    g=1;
    conf_ini(pos_ini_x, pos_ini_y,phi);
    
    conf_g(pos_ini_x, pos_ini_y, phi,g);


    return 0;
}

void conf_ini_pbc(double pos_ini_x[N],double pos_ini_y[N], double phi){
    int i, j;
    double x, y, dx, dy, r2;
    int aceptado;
    double L = sigma * sqrt(N * PI / (4.0 * phi));            
    double min_dist = sigma;       

    printf("L = %.3lf, N = %d, phi = %.3lf\n", L, N, phi);

    for (i = 0; i < N; i++) {
        int intentos = 0;
        do {
            aceptado = 1;

            x = L * Random();
            y = L * Random();

            
            for (j = 0; j < i; j++) {
                if(accept(x,pos_ini_x[j],y,pos_ini_y[j],phi)==1){
                    aceptado = 0;
                    break;
                }
            }

            intentos++;
            if (intentos > 100000) {
                printf("No se pudo colocar la partícula %d \n", i);
                break;
            }
        } while (!aceptado);

        pos_ini_x[i] = x;
        pos_ini_y[i] = y;
    }

    printf("Configuración inicial generada correctamente.\n");

    guardar_fichero(pos_ini_x, pos_ini_y, "conf_ini_cuadrado", N);

}

void confs(double phi, double vars[T]){
    int z,i,j,t,p;
    double pos_t_x[N],pos_t_y[N],pos_ini_x[N],pos_ini_y[N], pos_msd_x[N], pos_msd_y[N];
    double deltas[6]={0.3,0.003,0.01,0.03,0.1,0.001};
    double delta;
    double L=sigma * sqrt(N * PI / (4.0 * phi));

    for(z=0;z<6;z++){
        delta=deltas[z];
        printf("%d \n",z);

        conf_ini_pbc(pos_ini_x,pos_ini_y,phi);

        for( i=0;i<N;i++){
            pos_t_x[i]=pos_ini_x[i];
            pos_t_y[i]=pos_ini_y[i];
            pos_msd_x[i]=pos_ini_x[i];
            pos_msd_y[i]=pos_ini_y[i];
        }

        for (t=0; t<T-1; t++){

            for(i=0;i<N;i++){
                p=N*Random();
                //printf("%d \n",p);
                try(p,delta,pos_t_x, pos_t_y, pos_msd_x, pos_msd_y,phi);
            }

            vars[t]=msd(pos_ini_x, pos_ini_y,pos_msd_x,pos_msd_y);
        

        }   


        char nom[512];  
        snprintf(nom, sizeof(nom),
                "msd_%d.txt",z);

        guardar_fichero(vars,vars,nom,T);

    }
}

void conf_ini(double pos_x[N], double pos_y[N], double phi) {
    int i, j;
    double x, y, dx, dy, r2;
    int aceptado;
    double L1 = 125.0;     
    //L1=  10* sigma * sqrt(N * PI / (4.0 * phi));     
    double L2 = L1 * 0.1;          
    double min_dist = sigma;       

    printf("Lx = %.3lf, Ly = %.3lf, N = %d, phi = %.3lf\n", L2, L1, N, phi);

    for (i = 0; i < N; i++) {
        int intentos = 0;
        do {
            aceptado = 1;

            
            x = (sigma / 2.0) + (L2 - sigma) * Random();
            y = (sigma / 2.0) + (L1 - sigma) * Random();

           
            for (j = 0; j < i; j++) {
                dx = x - pos_x[j];
                dy = y - pos_y[j];
                r2 = dx * dx + dy * dy;

                if (r2 < min_dist * min_dist) {
                    aceptado = 0;
                    break;
                }
            }

            intentos++;
            if (intentos > 100000) {
                printf("No se pudo colocar la partícula %d \n", i);
                break;
            }
        } while (!aceptado);

        pos_x[i] = x;
        pos_y[i] = y;
    }

    printf("Configuración inicial generada correctamente.\n");

    guardar_fichero(pos_x, pos_y, "conf_ini_no_overlap_nowall", N);
}

double Random(void){
    double r;
    ig1 = (ind_ran - 24) & 0xFF;
    ig2 = (ind_ran - 55) & 0xFF;
    ig3 = (ind_ran - 61) & 0xFF;
    irr[ind_ran] = irr[ig1] + irr[ig2];
    ir1 = (irr[ind_ran] ^ irr[ig3]);
    ind_ran = (ind_ran + 1) & 0xFF;
    r = ir1 * NormRANu;
    return r;
}

void ini_ran(int SEMILLA){

    int INI,FACTOR,SUM,i;
    srand(SEMILLA);
    INI=SEMILLA;
    FACTOR=67397;
    SUM=7364893;
    for(i=0;i<256;i++){
        INI=(INI*FACTOR+SUM);
        irr[i]=INI;
    }
    ind_ran=ig1=ig2=ig3=0;
}

int accept(double x1, double x2, double y1, double y2, double phi){
    double r, dx,dy;
    double L = sigma * sqrt(N * PI / (4.0 * phi));
    dx=fabs(x1-x2);
    if(dx>L-dx){
        dx=L-dx;
    }
    dy=fabs(y1-y2);
    if(dy>L-dy){
        dy=L-dy;
    }
    r=sqrt(dx*dx+dy*dy);
    if(r>sigma){
        return 0;
    }
    else{
        return 1;
    }
}

int accept_g(double x1, double x2, double y1, double y2, double phi){
    double r, dx,dy;
    double L1 = 10*sigma * sqrt(N * PI / (4.0 * phi));
    //L1=125;
    double L2=L1*0.1;
    dx=fabs(x1-x2);
    if(dx>L2-dx){
        dx=L2-dx;
    }
    dy=fabs(y1-y2);
    if(dy>L1-dy){
        dy=L1-dy;
    }
    r=sqrt(dx*dx+dy*dy);
    if(r>sigma){
        return 0;
    }
    else{
        return 1;
    }
}

int accept_wall(double x, double y, double phi){
    double r, dx,dy;
    double L1 = 10*sigma * sqrt(N * PI / (4.0 * phi));
    L1=125;
    double L2=L1*0.1;
    dx=x;
    if(dx>L2-dx){
        dx=L2-dx;
    }
    dy=y;
    if(dy>L1-dy){
        dy=L1-dy;
    }
    
    if(dx>sigma*0.5 && dy>sigma*0.5){
        return 0;
    }
    else{
        return 1;
    }
}

void try(int p, double delta, double pos_t_x[N], double pos_t_y[N],double pos_msd_x[N], double pos_msd_y[N], double phi) {
    int i, aceptado;
    double x, y, dx, dy, x_msd, y_msd;
    double L = sigma * sqrt(N * PI / (4.0 * phi));
    

    dx = (Random() - 0.5) * delta;
    //printf("\n dx=%lf",dx);
    dy = (Random() - 0.5) * delta;

    x = pos_t_x[p] + dx;
    y = pos_t_y[p] + dy;
    x_msd = pos_msd_x[p] + dx;
    y_msd = pos_msd_y[p] + dy;

    // Condiciones periódicas
    if (x >= L) x -= L;
    if (x < 0)  x += L;
    if (y >= L) y -= L;
    if (y < 0)  y += L;

    
    aceptado = 0;
    for (i = 0; i < N; i++) {
        if (i != p) {
            if (accept(x, pos_t_x[i], y, pos_t_y[i], phi) == 1) {
            aceptado = 1; 
            break;
        }
    }
}
    if (aceptado==0)
    {
        pos_t_x[p] = x;
        pos_t_y[p] = y;

        pos_msd_x[p] = x_msd;
        pos_msd_y[p] = y_msd;
        //printf("\n cambio: x=%lf\n",x);
    }
    
}

void guardar_fichero(double *x, double *y, const char *nombre, int n){

    char ruta[512];  // buffer para la ruta completa

    // Construir la ruta completa (ajusta el directorio si quieres)
    snprintf(ruta, sizeof(ruta),
             "C:\\Users\\anica\\OneDrive\\Escritorio\\fiesta\\%s.txt",
             nombre);

    FILE *fp =fopen(ruta, "w"); 
    if (!fp) {
        perror("Error al abrir el archivo para escribir");
        exit(1);
    }

    for (int i = 0; i < n; i++) {
        fprintf(fp, "%lf %lf\n", x[i], y[i]);
    }

    fclose(fp);
}

void guardar_datos(double pos_x[N][T], double pos_y[N][T]) {
    FILE *f = fopen("C:\\Users\\anica\\OneDrive\\Escritorio\\fiesta\\trayectorias_2.csv", "w");
    if (f == NULL) {
        perror("Error al abrir el archivo");
        return;
    }

    // Cabecera opcional
    fprintf(f, "t,i,x,y\n");

    for (int t = 0; t < T; t++) {
        for (int i = 0; i < N; i++) {
            fprintf(f, "%d,%d,%.6f,%.6f\n", t, i, pos_x[i][t], pos_y[i][t]);
        }
    }

    fclose(f);
}

double msd(double *data_ox, double *data_oy,double *data_tx, double *data_ty){
    double ro,r,sum=0;

    for (int i=0; i<N;i++){
        ro=sqrt(data_ox[i]*data_ox[i]+data_oy[i]*data_oy[i]);
        r=sqrt(data_tx[i]*data_tx[i]+data_ty[i]*data_ty[i]);
        sum=sum+(r-ro)*(r-ro);
    }

    return sum/N;
}

void try_g( int p, double delta, double pos_t_x[N], double pos_t_y[N], double phi, double g, int *n_aceptado, int *n_total){
    int i, aceptado;
    double x, y, dx, dy,z;
    //double delta=sigma*0.5;
    double L = sigma * sqrt(N * PI / (4.0 * phi));
    double temp=1;
    double beta=1/(kb*temp);
    double E;
    double m=1.0;

    (*n_total)++;

    aceptado = 1; 

    dx = (Random() - 0.5) * delta;
    //printf("\n dx=%lf",dx);
    dy = (Random() - 0.5) * delta;

    x = pos_t_x[p] + dx;
    y = pos_t_y[p] + dy;


    if (accept_wall(x, y, phi) == 1) aceptado = 0;
    for (i = 0; i < N; i++) {
        if (i != p && accept_g(x, pos_t_x[i], y, pos_t_y[i], phi) == 1) {
            aceptado = 0;
            break;
        }
    }

    if (aceptado == 1) {
        double E = exp(-beta * g * m * dy);
        double z = Random();
    
        if (z< E) {
            pos_t_x[p] = x;
            pos_t_y[p] = y;
        (*n_aceptado)++;
            //printf("estoy ACEPTANDO\n");
        }
        //printf("E=%lf, R=%lf, dy=%lf\n", E, z, dy);

    }

}

void conf_triang(double pos_ini_x[N], double pos_ini_y[N], double phi){
    double dx, dy, shift, x, y;
    int i, j, count = 0;
    double L = sigma * sqrt(N * PI / (4.0 * phi));
    int n_x = (int)sqrt(N);
    int n_y = (int)(N / n_x) + 1;     
    double pos_t_x[N], pos_t_y[N], vars[T], pos_msd_x[N], pos_msd_y[N];
    int t,p;
    double delta=0.1;

    dx = L / (n_x - 1);              
    dy = L / ((n_y - 1) * sqrt(3.0)/2.0); 

    for (j = 0; j < n_y && count < N; j++) {
        y = j * dy;
        if (y > L) break;

        shift = (j % 2 == 0) ? 0.0 : dx / 2.0;  

        for (i = 0; i < n_x && count < N; i++) {
            x = i * dx + shift;
            if (x > L) break;

            pos_ini_x[count] = x;
            pos_ini_y[count] = y;
            count++;
        }
    }

    

    char nom1[512];  
    snprintf(nom1, sizeof(nom1),
             "conf_triang_%f",phi);

    guardar_fichero(pos_ini_x, pos_ini_y,nom1,N);

    

    for( i=0;i<N;i++){
        pos_t_x[i]=pos_ini_x[i];
        pos_t_y[i]=pos_ini_y[i];
        pos_msd_x[i]=pos_ini_x[i];
        pos_msd_y[i]=pos_ini_y[i];
    }

    for (t=0; t<T-1; t++){

        for(i=0;i<N;i++){
            p=N*Random();
            //printf("%d \n",p);
            try(p,delta,pos_t_x,pos_t_y,pos_msd_x,pos_msd_y, phi);
        }

        vars[t]=msd(pos_ini_x, pos_ini_y,pos_msd_x,pos_msd_y);

        if(t==750){
            char nom3[512];  
            snprintf(nom3, sizeof(nom3),
                    "conf_triang_int_%f",phi);

            guardar_fichero(pos_t_x, pos_t_y, nom3 , N);

        }
     

    }


    char nom[512];  
    snprintf(nom, sizeof(nom),
             "msd_%f",phi);

    guardar_fichero(vars,vars,nom,T);

    char nom2[512];  
    snprintf(nom2, sizeof(nom2),
             "conf_triang_fin_%f",phi);

    guardar_fichero(pos_t_x, pos_t_y, nom2 , N);

    


}

void conf_g(double pos_ini_x[N], double pos_ini_y[N], double phi, double g){
    int i, j;
    double L1 = 10*sigma * sqrt(N * PI / (4.0 * phi));
    L1=125;
    double L2=L1*0.1;   
    double pos_t_x[N], pos_t_y[N];
    int t,p;
    double delta=0.1;
    int n_aceptado=0;
    int n_total=0;


    guardar_fichero(pos_ini_x, pos_ini_y, "conf_g_ini", N);

    for( i=0;i<N;i++){
        pos_t_x[i]=pos_ini_x[i];
        pos_t_y[i]=pos_ini_y[i];
    }

    for (t=0; t<T-1; t++){

        for(i=0;i<N;i++){
            p=N*Random();
            //printf("%d \n",p);
            try_g(p,delta,pos_t_x,pos_t_y, phi,g, &n_aceptado, &n_total);
        }

    }



    guardar_fichero(pos_t_x, pos_t_y, "conf_g_fin_3", N);
    printf("Aceptados=%d de %d\n",n_aceptado,n_total);


}