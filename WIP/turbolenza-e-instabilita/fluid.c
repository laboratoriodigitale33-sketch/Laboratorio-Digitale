/* Fluidodinamica 2D, Lattice Boltzmann D2Q9 (BGK), unita' di reticolo.
 * Compilazione: build_wasm.py fluid, dalla cartella Simulazioni.
 */
#include <math.h>
#include <string.h>

#define NX 390
#define NY 208
#define N (NX * NY)
#define IX(x,y) ((x) + (y) * NX)

static float _ux[N], _uy[N], _pres[N], _vort[N], _dye[N], dye_tmp[N];
static unsigned char _wall[N];
static int current_scenario;
static float inlet_vel = 0.09f, viscosity = 0.0065f;
static int ticks;
static unsigned int rng;

static float randf(void) {
    rng = rng * 1664525u + 1013904223u;
    return (float)(rng >> 16) / 65535.0f - 0.5f;
}

void set_params(float vel, float visc) {
    inlet_vel = vel;
    viscosity = visc;
}

static void add_walls(void) {
    int i;
    if (current_scenario != 4) return;
    for (i = 0; i < NX; i++) {
        _wall[IX(i, 0)]    = 1;
        _wall[IX(i, NY-1)] = 1;
    }
}

void build_obstacle(int scenario, int param) {
    int i, j;
    memset(_wall, 0, N);
    current_scenario = scenario;

    int cx = NX * 28 / 100;
    int cy = NY / 2;
    int r  = param;   /* raggio o parametro geometrico */

    switch (scenario) {

    case 0: /* Cilindro singolo */
        for (j = 0; j < NY; j++)
            for (i = 0; i < NX; i++) {
                int dx = i-cx, dy = j-cy;
                if (dx*dx + dy*dy < r*r) _wall[IX(i,j)] = 1;
            }
        break;

    case 1: /* Due cilindri accoppiati: gap jet + scie interagenti */
        for (j = 0; j < NY; j++)
            for (i = 0; i < NX; i++) {
                int r2 = r * 9 / 10;
                int gap = r * 15 / 10;
                int off = r2 + gap / 2;
                int dx1 = i - (cx - r / 7);
                int dx2 = i - (cx + r / 7);
                int dy1 = j - (cy - off), dy2 = j - (cy + off);
                if (dx1*dx1+dy1*dy1 < r2*r2 || dx2*dx2+dy2*dy2 < r2*r2)
                    _wall[IX(i,j)] = 1;
            }
        break;

    case 2: /* Getto da una fessura */
        {
            int gap  = param;
            int xpos = NX * 28 / 100;
            for (j = 0; j < NY; j++) {
                int inGap = (j >= NY/2 - gap/2 && j < NY/2 - gap/2 + gap);
                if (!inGap)
                    for (i = xpos-2; i <= xpos+2; i++)
                        _wall[IX(i,j)] = 1;
            }
        }
        break;

    case 3: /* Griglia sfalsata di ostacoli: interazione fra scie */
        {
            int r2   = r * 48 / 100;
            int xs[] = {NX*24/100, NX*40/100, NX*56/100, NX*72/100};
            int pi, yi;
            if (r2 < 5) r2 = 5;
            for (j = 0; j < NY; j++) {
                for (i = 0; i < NX; i++) {
                    for (pi = 0; pi < 4; pi++) {
                        int rows = (pi % 2) ? 4 : 3;
                        for (yi = 0; yi < rows; yi++) {
                            int yperc = (pi % 2) ? 20 + yi * 20 : 30 + yi * 20;
                            int dx = i - xs[pi];
                            int dy = j - (NY * yperc / 100);
                            if (dx*dx + dy*dy < r2*r2) _wall[IX(i,j)] = 1;
                        }
                    }
                }
            }
        }
        break;

    case 4: /* Gradino — backward-facing step */
        for (j = 0; j < NY/2; j++)
            for (i = 0; i < NX/4; i++)
                _wall[IX(i,j)] = 1;
        break;

    case 5: /* Kelvin-Helmholtz: no ostacolo, shear layer */
        /* Nessun ostacolo. L'init del campo velocità va fatto separatamente. */
        break;
    }

    add_walls();
}


/* Le popolazioni sono conservate dopo la collisione. Il passo successivo
 * raccoglie i nove valori dai vicini e scrive nell'altro buffer. */
static const int cx[9] = {0, 1, 0,-1, 0, 1,-1,-1, 1};
static const int cy[9] = {0, 0, 1, 0,-1, 1, 1,-1,-1};
static const int opp[9] = {0,3,4,1,2,7,8,5,6};
static const int mirror[9] = {0,1,4,3,2,8,7,6,5};
static const float weight[9] = {4.f/9,1.f/9,1.f/9,1.f/9,1.f/9,1.f/36,1.f/36,1.f/36,1.f/36};
typedef float Lattice[9][N];
static Lattice lattice_a, lattice_b;
static float (*src)[N] = lattice_a, (*dst)[N] = lattice_b;
static unsigned char boundary[N];

static inline float equilibrium(int q, float rho, float u, float v) {
    float cu = 3.f * (cx[q]*u + cy[q]*v);
    return weight[q]*rho * (1.f + cu + 0.5f*cu*cu - 1.5f*(u*u+v*v));
}

static int wrap(int x, int length) {
    return x < 0 ? x + length : x >= length ? x - length : x;
}

static float stripe(int j, int width) {
    return ((j / width) & 1) ? 0.f : 1.f;
}

void refresh_inlet_dye(int width) {
    if (current_scenario == 5 || width < 1) return;
    for (int j=0; j<NY; j++)
        if (!_wall[IX(0,j)]) _dye[IX(0,j)] = stripe(j, width);
}

void reset_fields(void) {
    ticks = 0;
    rng = 12345u;
    memset(_pres, 0, sizeof _pres);
    memset(_vort, 0, sizeof _vort);
    memset(boundary, 0, sizeof boundary);
    for (int j=0; j<NY; j++) {
        for (int i=0; i<NX; i++) {
            int k = IX(i,j);
            if (!i || !j || i==NX-1 || j==NY-1) boundary[k] = 1;
            else for (int q=1; q<9; q++)
                if (_wall[k+IX(cx[q],cy[q])]) boundary[k] = 1;

            // Lieve inclinazione iniziale, nulla sui bordi. Nessun forcing periodico.
            float u = inlet_vel;
            float v = inlet_vel * 0.04f * sinf(3.14159265f * j/(NY-1))*sinf(3.14159265f * i/(NX-1));
            float d = stripe(j, 13);
            if (current_scenario == 5) {
                /* Strato di taglio con perturbazione iniziale periodica. */
                float phase = 6.283185307f * i/NX;
                float y = (j - (NY-1)*0.5f)/3.2f;
                u = -inlet_vel*tanhf(y);
                v = inlet_vel * expf(-0.15f*y*y) *
                    (0.09f*sinf(6*phase) + 0.006f*sinf(phase));
                d = 0.5f - 0.5f*tanhf(y*2.f);
            } else if (current_scenario == 2 || current_scenario == 4) {
                // Il getto e l'espansione partono da quiete con un debole rumore.
                u = 0;
                v = randf()*inlet_vel*0.002f;
            }
            if (_wall[k]) u = v = d = 0;
            _ux[k] = u;
            _uy[k] = v;
            _dye[k] = d;
            for (int q=0; q<9; q++) src[q][k] = equilibrium(q,1,u,v);
        }
    }
}

void init_kelvin_helmholtz(void) {
    reset_fields();
}

static inline void stream_boundary(float f[9], int i, int j, int k, float inlet, float in_rho, float out_rho, float du) {
    int kh = current_scenario == 5;
    if (!kh && i==0) {
        for (int q=0; q<9; q++) f[q] = equilibrium(q,in_rho,inlet,0);
        return;
    }
    for (int q=0; q<9; q++) {
        int x = i-cx[q], y = j-cy[q], dir = q;
        if (x<0 || x>=NX) x = kh ? wrap(x,NX) : i;
        if (y<0 || y>=NY) {
            // Riflessione speculare: scorrimento libero sul bordo esterno.
            y = j;
            dir = mirror[q];
        }
        int neighbor = IX(x,y);
        f[q] = _wall[neighbor] ? src[opp[q]][k] : src[dir][neighbor];
    }
    if (kh || i != NX-1) return;

    // Ingresso uniforme. All'uscita si estrapola solo la parte fuori equilibrio.
    int n = k-1;
    float rho = 1 + 3*_pres[n], u = _ux[n], v = _uy[n];
    for (int q=0; q<9; q++) {
        f[q] = dst[q][n] - equilibrium(q,rho,u,v) + equilibrium(q,out_rho,u+du,v);
    }
}

static void collide(void) {
    float omega = 1.f / (0.5f + 3.f*viscosity);
    float inlet = inlet_vel;
    if (current_scenario==2 || current_scenario==4) {
        float t = fminf(1, ticks/700.f);
        inlet *= t*t*(3-2*t);
    }
    // Condizione caratteristica per l'onda acustica media all'uscita.
    // Mantiene la caratteristica uscente e rilassa quella entrante
    // rispetto alla portata imposta e alla densita' di riferimento.
    float in_rho = 1, out_rho = 1, du = 0;
    if (current_scenario != 5) {
        float pressure = 0, flux = 0;
        int count = 0, width = 0;
        float input_p = 0;
        for (int j=0; j<NY; j++) {
            int k = IX(NX-2,j);
            if (!_wall[k]) {
                pressure += _pres[k];
                flux += _ux[k];
                count++;
            }
            if (!_wall[IX(0,j)]) {
                flux -= inlet;
                input_p += _pres[IX(1,j)];
                width++;
            }
        }
        // Il serbatoio a monte segue la pressione media della prima sezione.
        in_rho += 3*input_p/width;
        const float cs = 0.577350269f;
        out_rho += 1.5f * (pressure + cs*flux)/count;
        du = 0.5f * (pressure/cs - flux)/count;
    }
    for (int j=0; j<NY; j++) {
        for (int i=0; i<NX; i++) {
            int k = IX(i,j);
            float f[9];
            if (boundary[k]) {
                if (_wall[k]) continue;
                stream_boundary(f,i,j,k,inlet,in_rho,out_rho,du);
            } else {
                for (int q=0; q<9; q++) f[q] = src[q][k-IX(cx[q],cy[q])];
            }
            float rho = f[0]+(f[1]+f[3])+(f[2]+f[4])+(f[5]+f[7])+(f[6]+f[8]);
            float a = f[5]-f[7], b = f[6]-f[8];
            float u = (f[1]-f[3]+a-b)/rho;
            float v = (f[2]-f[4]+a+b)/rho;
            _ux[k] = u;
            _uy[k] = v;
            _pres[k] = (rho-1.f)/3.f;
            for (int q=0; q<9; q++)
                dst[q][k] = f[q] + omega*(equilibrium(q,rho,u,v)-f[q]);
        }
    }
    float (*swap)[N] = src;
    src = dst;
    dst = swap;
}

/* Caratteristiche a ritroso, pesi rinormalizzati vicino ai solidi.
 * Il campo passivo non retroagisce sulle velocita'. */
static float lower[N], upper[N];

static void advect(const float *field, float *result, float dt) {
    int kh = current_scenario == 5;
    for (int j=0; j<NY; j++) {
        for (int i=0; i<NX; i++) {
            int k = IX(i,j);
            if (_wall[k] || (!i && !kh)) { result[k] = field[k]; continue; }
            float x = i-dt*_ux[k], y = j-dt*_uy[k];
            if (!kh) x = fminf(NX-1, fmaxf(0,x));
            y = fminf(NY-1, fmaxf(0,y));
            int ix = (int)floorf(x), iy = (int)y;
            float sx = x-ix, sy = y-iy;
            int x0 = wrap(ix,NX), x1 = wrap(ix+1,NX);
            int y1 = iy==NY-1 ? iy : iy+1;
            int a=IX(x0,iy), b=IX(x1,iy), c=IX(x0,y1), d=IX(x1,y1);
            float wa=(1-sx)*(1-sy), wb=sx*(1-sy), wc=(1-sx)*sy, wd=sx*sy;
            if (boundary[k]) {
                if (_wall[a]) wa=0;
                if (_wall[b]) wb=0;
                if (_wall[c]) wc=0;
                if (_wall[d]) wd=0;
            }
            float total = wa+wb+wc+wd;
            float value = total > 0 ? (wa*field[a]+wb*field[b]+wc*field[c]+wd*field[d])/total : field[k];
            if (dt > 0) {
                lower[k] = fminf(fminf(field[a],field[b]),fminf(field[c],field[d]));
                upper[k] = fmaxf(fmaxf(field[a],field[b]),fmaxf(field[c],field[d]));
                result[k] = value;
            } else {
                // Correzione di MacCormack limitata agli estremi locali.
                float corrected = field[k] + 0.5f*(result[k]-value);
                result[k] = fmaxf(lower[k],fminf(upper[k],corrected));
            }
        }
    }

}

int step(void) {
    ticks++;
    collide();
    // Un passo del colorante ogni quattro passi LBM, anche a frame rate variabile.
    if (!(ticks % 4)) {
        for (int k=0; k<N; k++)
            if (!(_pres[k] > -0.15f && _pres[k] < 0.15f &&
                fabsf(_ux[k]) < 0.45f && fabsf(_uy[k]) < 0.45f)) return 0;
        advect(_dye, dye_tmp, 4.f);
        advect(dye_tmp, _dye, -4.f);
    }
    return 1;
}

void compute_vorticity(void) {
    int kh = current_scenario == 5;
    for (int j=0; j<NY; j++) {
        for (int i=0; i<NX; i++) {
            int k=IX(i,j);
            int l = i ? k-1 : kh ? k+NX-1 : k;
            int r = i<NX-1 ? k+1 : kh ? k-NX+1 : k;
            int a = j ? k-NX : k, b = j<NY-1 ? k+NX : k;
            // Asse verticale del canvas verso il basso. Positivo = antiorario.
            _vort[k] = _wall[k] ? 0 : (_ux[b]-_ux[a])*(a==k || b==k ? 1.f : 0.5f)
                                    - (_uy[r]-_uy[l])*(l==k || r==k ? 1.f : 0.5f);
        }
    }
}

/* Impulso sull'equilibrio locale a densita' costante. Lascia invariata
 * la parte fuori equilibrio e persiste nel reticolo al passo seguente. */
static void impulse(int k, float du, float dv) {
    if (_wall[k]) return;
    float u = _ux[k], v = _uy[k], rho = 1.f + 3.f*_pres[k];
    float x = u+du, y = v+dv;
    if (x*x+y*y > 0.18f*0.18f) return;
    for (int q=0; q<9; q++)
        src[q][k] += equilibrium(q,rho,x,y)-equilibrium(q,rho,u,v);
    _ux[k]=x;
    _uy[k]=y;
}

void add_force(int x, int y, float fx, float fy, int radius) {
    if (radius<=0) return;
    float scale = 0.032f / fmaxf(0.032f,hypotf(fx,fy));
    for (int j=y-radius; j<=y+radius; j++)
        for (int i=x-radius; i<=x+radius; i++) {
            if (i<1 || i>=NX-1 || j<1 || j>=NY-1) continue;
            float w = 1.f - ((i-x)*(i-x)+(j-y)*(j-y))/(float)(radius*radius);
            if (w>0) impulse(IX(i,j),fx*w*w*scale,fy*w*w*scale);
        }
}

void add_turbulence(float strength) {
    for (int j=10; j<NY-10; j+=12)
        for (int i=12; i<NX-12; i+=12)
            add_force(i,j,randf()*strength,randf()*strength,10);
}

float         *get_ux(void)   { return _ux;   }
float         *get_uy(void)   { return _uy;   }
float         *get_vort(void) { return _vort; }
float         *get_pres(void) { return _pres; }
float         *get_dye(void)  { return _dye;  }
unsigned char *get_wall(void) { return _wall; }
