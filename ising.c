#define _GNU_SOURCE
/*
 * ising.c — 2-D Ising Model Simulation
 *
 * Physics  : Square-lattice ferromagnetic Ising model with periodic
 *            boundary conditions.  Two Monte Carlo algorithms:
 *              • Metropolis single-spin-flip (default)
 *              • Wolff single-cluster flip (W key) — eliminates critical
 *                slowing-down near T_c
 *            Exact Curie temperature (Onsager 1944):
 *              k_B T_c = 2J / ln(1+√2) ≈ 2.2692 J
 *
 * Units    : J = k_B = 1.  Temperature in units of J/k_B.
 *
 * Rendering: Spin lattice → pixel buffer → SDL texture (fast, one
 * upload/frame). Right panel: live magnetisation, energy, susceptibility,
 *            specific heat, and a temperature dial.
 *
 * Recording: Press V to start/stop MP4 capture via ffmpeg pipe.
 *
 * Compile  : gcc -O3 -std=c17 ising.c -o ising \
 *                $(pkg-config --cflags --libs sdl2 SDL2_ttf) -lm
 */

#include <SDL2/SDL.h>
#include <SDL2/SDL_ttf.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

/* ── tuneable constants ─────────────────────────────────────────────────── */
#define L 1024        /* lattice side length (L×L spins)         */
#define N ((L) * (L)) /* total spins                              */
#define J 1.0         /* coupling constant                        */
#define TC 2.26918531 /* Onsager critical temperature (kB=J=1)    */

#define WIN_W 1300
#define WIN_H 800
#define PANEL_W 340
#define SIM_W (WIN_W - PANEL_W) /* must be >= L for 1:1 rendering   */

/* stats ring buffer length (for computing variance → χ, C) */
#define STATS_BUF 2000
/* history plot length (pixels) */
#define PLOT_H_PX 80
#define PLOT_W_PX (PANEL_W - 24)

/* ── lattice ─────────────────────────────────────────────────────────────── */
static int8_t spin[N];         /* ±1                                      */
static uint32_t pixels[L * L]; /* BGRA pixel buffer for SDL texture        */

/* ── inline helpers ─────────────────────────────────────────────────────── */
static inline int idx(int i, int j) { return i * L + j; }
/* periodic boundary */
static inline int pbc(int x) { return (x + L) % L; }

/* ── fast Marsaglia xorshift RNG ─────────────────────────────────────────── */
static uint32_t rng_state = 123456789u;
static inline uint32_t rng_u32(void) {
  rng_state ^= rng_state << 13;
  rng_state ^= rng_state >> 17;
  rng_state ^= rng_state << 5;
  return rng_state;
}
static inline double rng_double(void) {
  return (rng_u32() >> 1) * (1.0 / 2147483648.0);
}
static inline int rng_spin(void) { return (rng_u32() & 1) ? 1 : -1; }

/* ── Boltzmann lookup table ──────────────────────────────────────────────── */
/* dE ∈ {-8,-4,0,4,8}*J for a flip on a 2D square lattice.
   We store exp(-dE/T) for dE>0 only; accept probability for dE<=0 is 1.
   Index: dE/4 + 2  →  {0,1,2,3,4} */
static double boltz[5];
static void build_boltz(double T) {
  for (int k = 0; k < 5; k++) {
    double dE = (k - 2) * 4.0 * J;
    boltz[k] = (dE <= 0.0) ? 1.0 : exp(-dE / T);
  }
}
/* nn_sum ∈ {-4,-2,0,2,4}, dE = 2*J*s*nn_sum */
static inline double boltz_prob(int s, int nn_sum) {

  /* nn_sum is even, so s*nn_sum ∈ {-4,-2,0,2,4} */
  int k = (s * nn_sum) / 2 + 2; /* maps to {0,1,2,3,4} */
  return boltz[k];
}

/* ── simulation state ────────────────────────────────────────────────────── */
typedef struct {
  double T;      /* temperature                                    */
  double mag;    /* instantaneous magnetisation per spin           */
  double energy; /* instantaneous energy per spin                  */

  /* running accumulators for current temperature (reset on T change) */
  double acc_m;  /* sum |m|                                        */
  double acc_m2; /* sum m²                                         */
  double acc_e;  /* sum e                                          */
  double acc_e2; /* sum e²                                         */
  long acc_n;    /* number of samples                              */

  /* derived quantities (updated each frame) */
  double chi;    /* susceptibility  = N*(⟨m²⟩-⟨|m|⟩²)/T          */
  double Cv;     /* specific heat   = N*(⟨e²⟩-⟨e⟩²)/T²           */
  double mean_m; /* ⟨|m|⟩                                         */
  double mean_e; /* ⟨e⟩                                            */

  /* history ring buffers for plots */
  float hist_m[STATS_BUF];
  float hist_e[STATS_BUF];
  float hist_chi[STATS_BUF];
  float hist_Cv[STATS_BUF];
  int hist_head;
  int hist_count;

  long total_sweeps; /* sweeps since start                             */
  int use_wolff;     /* 0=Metropolis, 1=Wolff                          */
  int sweeps_per_frame;
} Sim;

/* ── initialise lattice ──────────────────────────────────────────────────── */
static void lattice_init(double T) {
  /* hot start above Tc, cold start below */
  for (int i = 0; i < N; i++)
    spin[i] = (T > TC) ? rng_spin() : 1;
}

static void sim_reset_accumulators(Sim *s) {
  s->acc_m = s->acc_m2 = s->acc_e = s->acc_e2 = 0.0;
  s->acc_n = 0;
  s->chi = s->Cv = 0.0;
}

static Sim sim_init(double T) {
  Sim s;
  memset(&s, 0, sizeof(s));
  s.T = T;
  s.sweeps_per_frame = 4;
  s.use_wolff = 0;
  lattice_init(T);
  sim_reset_accumulators(&s);
  build_boltz(T);
  return s;
}

/* ── measure instantaneous magnetisation and energy ─────────────────────── */
static void measure(Sim *s) {
  long sum_s = 0;
  double sum_e = 0.0;
  for (int i = 0; i < L; i++)
    for (int j = 0; j < L; j++) {
      int si = spin[idx(i, j)];
      sum_s += si;
      /* count right + down neighbors only to avoid double-counting */
      sum_e += si * (spin[idx(pbc(i + 1), j)] + spin[idx(i, pbc(j + 1))]);
    }
  s->mag = (double)sum_s / N;
  s->energy = -J * sum_e / N;

  double am = fabs(s->mag);
  s->acc_m += am;
  s->acc_m2 += am * am;
  s->acc_e += s->energy;
  s->acc_e2 += s->energy * s->energy;
  s->acc_n += 1;

  if (s->acc_n > 1) {
    double inv = 1.0 / s->acc_n;
    double mm = s->acc_m * inv;
    double mm2 = s->acc_m2 * inv;
    double ee = s->acc_e * inv;
    double ee2 = s->acc_e2 * inv;
    s->mean_m = mm;
    s->mean_e = ee;
    s->chi = N * (mm2 - mm * mm) / s->T;
    double Tsq = s->T * s->T;
    s->Cv = N * (ee2 - ee * ee) / Tsq;
  }

  /* push to history ring */
  int h = s->hist_head;
  s->hist_m[h] = (float)fabs(s->mag);
  s->hist_e[h] = (float)s->energy;
  s->hist_chi[h] = (float)s->chi;
  s->hist_Cv[h] = (float)s->Cv;
  s->hist_head = (h + 1) % STATS_BUF;
  if (s->hist_count < STATS_BUF)
    s->hist_count++;
}

/* ── Metropolis sweep ────────────────────────────────────────────────────── */
static void metropolis_sweep(void) {
  for (int k = 0; k < N; k++) {
    int i = rng_u32() % L;
    int j = rng_u32() % L;
    int s = spin[idx(i, j)];
    int nn = spin[idx(pbc(i - 1), j)] + spin[idx(pbc(i + 1), j)] +
             spin[idx(i, pbc(j - 1))] + spin[idx(i, pbc(j + 1))];
    double p = boltz_prob(s, nn);
    if (p >= 1.0 || rng_double() < p)
      spin[idx(i, j)] = -s;
  }
}

/* ── Wolff single-cluster flip ───────────────────────────────────────────── */
/* BFS stack — stack allocated once, reused */
static int wolff_stack[N];

static void wolff_step(double T) {
  /* seed spin */
  int si0 = rng_u32() % L;
  int sj0 = rng_u32() % L;
  int s0 = spin[idx(si0, sj0)];

  double p_add = 1.0 - exp(-2.0 * J / T);

  /* mark array: use a generation counter to avoid memset each step */
  static uint32_t mark[N];
  static uint32_t gen = 0;
  gen++;

  int top = 0;
  wolff_stack[top++] = idx(si0, sj0);
  mark[idx(si0, sj0)] = gen;
  spin[idx(si0, sj0)] = -s0;

  while (top > 0) {
    int cur = wolff_stack[--top];
    int ci = cur / L, cj = cur % L;
    int neighbors[4] = {idx(pbc(ci - 1), cj), idx(pbc(ci + 1), cj),
                        idx(ci, pbc(cj - 1)), idx(ci, pbc(cj + 1))};
    for (int k = 0; k < 4; k++) {
      int nb = neighbors[k];
      if (mark[nb] != gen && spin[nb] == s0) {
        if (rng_double() < p_add) {
          mark[nb] = gen;
          spin[nb] = -s0;
          wolff_stack[top++] = nb;
        }
      }
    }
  }
}

/* ── update pixel buffer from spin array ─────────────────────────────────── */
static void update_pixels(void) {
  for (int k = 0; k < N; k++) {
    /* up=warm white, down=deep blue */
    pixels[k] = (spin[k] > 0)
                    ? 0xFFF5E0FFu /* BGRA: B=FF G=E0 R=F5 A=FF → warm white */
                    : 0xFF1A0A05u; /* BGRA: dark navy                         */
  }
}

/* ── SDL helpers ─────────────────────────────────────────────────────────── */
static void set_color(SDL_Renderer *r, uint8_t R, uint8_t G, uint8_t B,
                      uint8_t A) {
  SDL_SetRenderDrawColor(r, R, G, B, A);
}

static void fill_rect(SDL_Renderer *r, int x, int y, int w, int h) {
  SDL_Rect rc = {x, y, w, h};
  SDL_RenderFillRect(r, &rc);
}

static void draw_text(SDL_Renderer *rend, TTF_Font *font, const char *text,
                      int x, int y, uint8_t R, uint8_t G, uint8_t B) {
  SDL_Color col = {R, G, B, 255};
  SDL_Surface *surf = TTF_RenderUTF8_Blended(font, text, col);
  if (!surf)
    return;
  SDL_Texture *tex = SDL_CreateTextureFromSurface(rend, surf);
  if (tex) {
    SDL_Rect dst = {x, y, surf->w, surf->h};
    SDL_RenderCopy(rend, tex, NULL, &dst);
    SDL_DestroyTexture(tex);
  }
  SDL_FreeSurface(surf);
}

/* ── draw a mini line-plot of a ring-buffer history ─────────────────────── */
static void draw_plot(SDL_Renderer *rend, const float *buf, int head, int count,
                      int x0, int y0, int pw, int ph, float vmin, float vmax,
                      uint8_t R, uint8_t G, uint8_t B, const char *label,
                      TTF_Font *font) {
  /* background */
  set_color(rend, 15, 15, 25, 255);
  fill_rect(rend, x0, y0, pw, ph);
  set_color(rend, 50, 50, 70, 255);
  SDL_Rect border = {x0, y0, pw, ph};
  SDL_RenderDrawRect(rend, &border);

  if (count < 2)
    return;

  /* Tc reference line if within range */
  if (vmin < (float)TC && vmax > (float)TC) {
    float fy = y0 + ph - (TC - vmin) / (vmax - vmin) * ph;
    set_color(rend, 80, 80, 30, 150);
    SDL_RenderDrawLine(rend, x0, (int)fy, x0 + pw, (int)fy);
  }

  set_color(rend, R, G, B, 220);
  float prev_x = 0, prev_y = 0;
  for (int k = 0; k < count && k < pw; k++) {
    int ring_idx = ((head - count + k) + STATS_BUF) % STATS_BUF;
    float v = buf[ring_idx];
    float fx = x0 + (float)k * pw / (count > pw ? count : pw);
    float norm = (vmax > vmin) ? (v - vmin) / (vmax - vmin) : 0.5f;
    if (norm < 0)
      norm = 0;
    if (norm > 1)
      norm = 1;
    float fy = y0 + ph - norm * ph;
    if (k > 0)
      SDL_RenderDrawLineF(rend, prev_x, prev_y, fx, fy);
    prev_x = fx;
    prev_y = fy;
  }
  if (font)
    draw_text(rend, font, label, x0 + 3, y0 + 2, R, G, B);
}

/* ── draw the right info panel ───────────────────────────────────────────── */
static void draw_panel(SDL_Renderer *rend, TTF_Font *font_lg, TTF_Font *font_sm,
                       const Sim *s, int recording, int rec_frames) {
  int px0 = SIM_W + 8;

  set_color(rend, 12, 12, 22, 255);
  fill_rect(rend, SIM_W, 0, PANEL_W, WIN_H);
  set_color(rend, 55, 55, 80, 255);
  SDL_RenderDrawLine(rend, SIM_W, 0, SIM_W, WIN_H);

  /* title */
  draw_text(rend, font_lg, "2D Ising Model", px0, 6, 200, 180, 255);

  char buf[128];

  /* temperature bar */
  int y = 34;
  snprintf(buf, sizeof(buf), "T = %.4f J/k\xe2\x82\x99", s->T);
  draw_text(rend, font_sm, buf, px0, y, 255, 255, 200);
  y += 16;

  /* Tc marker */
  snprintf(buf, sizeof(buf), "T\xe2\x82\x9c = %.4f  (T/T\xe2\x82\x9c = %.3f)",
           TC, s->T / TC);
  int col_r = 180, col_g = 180, col_b = 100;
  if (fabs(s->T - TC) < 0.05) {
    col_r = 255;
    col_g = 100;
    col_b = 50;
  }
  draw_text(rend, font_sm, buf, px0, y, col_r, col_g, col_b);
  y += 16;

  /* phase label */
  const char *phase =
      (s->T < TC) ? "Ordered (ferromagnetic)" : "Disordered (paramagnetic)";
  draw_text(rend, font_sm, phase, px0, y, (s->T < TC) ? 100 : 180,
            (s->T < TC) ? 220 : 140, (s->T < TC) ? 100 : 180);
  y += 18;

  /* temperature slider bar */
  double Tmax = 5.0;
  int bar_w = PANEL_W - 20;
  int bar_x = SIM_W + 10;
  set_color(rend, 40, 40, 60, 255);
  fill_rect(rend, bar_x, y, bar_w, 8);
  int fill = (int)(s->T / Tmax * bar_w);
  if (fill > bar_w)
    fill = bar_w;
  set_color(rend, 100, 180, 255, 255);
  fill_rect(rend, bar_x, y, fill, 8);
  /* Tc marker on bar */
  int tc_x = bar_x + (int)(TC / Tmax * bar_w);
  set_color(rend, 255, 150, 50, 255);
  SDL_RenderDrawLine(rend, tc_x, y - 2, tc_x, y + 10);
  y += 18;

  /* algorithm */
  snprintf(buf, sizeof(buf), "Algorithm: %s",
           s->use_wolff ? "Wolff cluster" : "Metropolis");
  draw_text(rend, font_sm, buf, px0, y, 160, 200, 160);
  y += 15;
  snprintf(buf, sizeof(buf), "Sweeps/frame: %d   Total: %ld",
           s->sweeps_per_frame, s->total_sweeps);
  draw_text(rend, font_sm, buf, px0, y, 120, 120, 140);
  y += 15;
  snprintf(buf, sizeof(buf), "Samples: %ld", s->acc_n);
  draw_text(rend, font_sm, buf, px0, y, 120, 120, 140);
  y += 18;

  /* divider */
  set_color(rend, 50, 50, 75, 255);
  SDL_RenderDrawLine(rend, SIM_W + 4, y, WIN_W - 4, y);
  y += 8;

  /* observables */
  struct {
    const char *name;
    double val;
    uint8_t r, g, b;
  } obs[] = {
      {"|m| (magnetisation)", fabs(s->mag), 220, 220, 255},
      {"⟨|m|⟩", s->mean_m, 180, 180, 220},
      {"e  (energy/spin)", s->energy, 255, 200, 150},
      {"⟨e⟩", s->mean_e, 220, 170, 120},
      {"χ  (susceptibility)", s->chi, 150, 255, 200},
      {"Cv (specific heat)", s->Cv, 255, 150, 200},
  };
  for (int k = 0; k < 6; k++) {
    snprintf(buf, sizeof(buf), "%-22s %8.5f", obs[k].name, obs[k].val);
    draw_text(rend, font_sm, buf, px0, y, obs[k].r, obs[k].g, obs[k].b);
    y += 15;
  }
  y += 6;

  /* plots */
  set_color(rend, 50, 50, 75, 255);
  SDL_RenderDrawLine(rend, SIM_W + 4, y, WIN_W - 4, y);
  y += 6;

  int pw = PLOT_W_PX, ph = PLOT_H_PX;
  int px = SIM_W + 8;

  draw_plot(rend, s->hist_m, s->hist_head, s->hist_count, px, y, pw, ph, 0.0f,
            1.0f, 180, 180, 255, "|m|", font_sm);
  y += ph + 6;
  draw_plot(rend, s->hist_e, s->hist_head, s->hist_count, px, y, pw, ph, -2.0f,
            0.2f, 255, 180, 100, "energy/spin", font_sm);
  y += ph + 6;
  draw_plot(rend, s->hist_chi, s->hist_head, s->hist_count, px, y, pw, ph, 0.0f,
            fmaxf(1.0f, (float)(s->chi * 1.2f)), 100, 255, 180, "χ", font_sm);
  y += ph + 6;
  draw_plot(rend, s->hist_Cv, s->hist_head, s->hist_count, px, y, pw, ph, 0.0f,
            fmaxf(1.0f, (float)(s->Cv * 1.2f)), 255, 120, 180, "Cv", font_sm);
  y += ph + 8;

  /* controls */
  set_color(rend, 50, 50, 75, 255);
  SDL_RenderDrawLine(rend, SIM_W + 4, y, WIN_W - 4, y);
  y += 6;
  draw_text(rend, font_sm, "Controls", px0, y, 160, 160, 100);
  y += 14;
  draw_text(rend, font_sm, "Scroll / T↑T↓  – temperature", px0, y, 120, 120,
            140);
  y += 13;
  draw_text(rend, font_sm, "+/-    – sweeps per frame", px0, y, 120, 120, 140);
  y += 13;
  draw_text(rend, font_sm, "W      – toggle Wolff/Metropolis", px0, y, 120, 120,
            140);
  y += 13;
  draw_text(rend, font_sm, "H      – hot start (random)", px0, y, 120, 120,
            140);
  y += 13;
  draw_text(rend, font_sm, "C      – cold start (aligned)", px0, y, 120, 120,
            140);
  y += 13;
  draw_text(rend, font_sm, "R      – reset accumulators", px0, y, 120, 120,
            140);
  y += 13;
  draw_text(rend, font_sm, "V      – record video", px0, y, 120, 120, 140);
  y += 13;
  draw_text(rend, font_sm, "Q/Esc  – quit", px0, y, 120, 120, 140);

  /* recording indicator */
  if (recording) {
    uint32_t ms = SDL_GetTicks();
    if ((ms / 500) % 2 == 0) {
      set_color(rend, 220, 30, 30, 255);
      SDL_Rect dot = {WIN_W - 22, 8, 14, 14};
      SDL_RenderFillRect(rend, &dot);
    }
    set_color(rend, 220, 30, 30, 255);
    snprintf(buf, sizeof(buf), "REC %ds", rec_frames / 60);
    draw_text(rend, font_sm, buf, WIN_W - 80, 8, 220, 30, 30);
  }
}

/* ── main ────────────────────────────────────────────────────────────────── */
int main(void) {
  srand((unsigned)time(NULL));
  rng_state = (uint32_t)time(NULL) ^ 0xdeadbeef;

  if (SDL_Init(SDL_INIT_VIDEO) < 0) {
    fprintf(stderr, "SDL_Init: %s\n", SDL_GetError());
    return 1;
  }
  if (TTF_Init() < 0) {
    fprintf(stderr, "TTF_Init: %s\n", TTF_GetError());
    return 1;
  }

  SDL_Window *win = SDL_CreateWindow("2D Ising Model", SDL_WINDOWPOS_CENTERED,
                                     SDL_WINDOWPOS_CENTERED, WIN_W, WIN_H,
                                     SDL_WINDOW_SHOWN | SDL_WINDOW_RESIZABLE);
  SDL_Renderer *rend = SDL_CreateRenderer(
      win, -1, SDL_RENDERER_ACCELERATED | SDL_RENDERER_PRESENTVSYNC);
  if (!win || !rend) {
    fprintf(stderr, "Window/Renderer: %s\n", SDL_GetError());
    return 1;
  }

  /* texture for the spin lattice — L×L, BGRA */
  SDL_Texture *lattice_tex = SDL_CreateTexture(
      rend, SDL_PIXELFORMAT_BGRA32, SDL_TEXTUREACCESS_STREAMING, L, L);
  if (!lattice_tex) {
    fprintf(stderr, "Texture: %s\n", SDL_GetError());
    return 1;
  }

  /* font */
  const char *font_paths[] = {
      "/System/Library/Fonts/Supplemental/Arial.ttf",
      "/System/Library/Fonts/Helvetica.ttc",
      "/Library/Fonts/Arial.ttf",
      "/opt/homebrew/share/fonts/dejavu/DejaVuSans.ttf",
      "/usr/local/share/fonts/dejavu/DejaVuSans.ttf",
      "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
      "/usr/share/fonts/truetype/liberation/LiberationSans-Regular.ttf",
      "/usr/share/fonts/truetype/ubuntu/Ubuntu-R.ttf",
      "/usr/share/fonts/TTF/DejaVuSans.ttf",
      NULL};
  TTF_Font *font_lg = NULL, *font_sm = NULL;
  for (int i = 0; font_paths[i]; i++) {
    font_lg = TTF_OpenFont(font_paths[i], 15);
    font_sm = TTF_OpenFont(font_paths[i], 12);
    if (font_lg && font_sm)
      break;
    if (font_lg) {
      TTF_CloseFont(font_lg);
      font_lg = NULL;
    }
    if (font_sm) {
      TTF_CloseFont(font_sm);
      font_sm = NULL;
    }
  }
  if (!font_lg || !font_sm) {
    const char *env = getenv("ISING_FONT");
    if (env) {
      font_lg = TTF_OpenFont(env, 15);
      font_sm = TTF_OpenFont(env, 12);
    }
    if (!font_lg || !font_sm) {
      fprintf(stderr, "No TTF font found. Set ISING_FONT=/path/to/font.ttf\n");
      return 1;
    }
  }

  /* start just above Tc so the transition is immediately visible */
  static Sim sim;
  sim = sim_init(TC * 1.5);

  /* video recording */
  FILE *ffmpeg_pipe = NULL;
  uint8_t *pixel_buf = NULL;
  int recording = 0;
  int rec_frames = 0;

  SDL_SetRenderDrawBlendMode(rend, SDL_BLENDMODE_BLEND);

  int running = 1;
  SDL_Event ev;
  Uint32 last_ticks = SDL_GetTicks();

  while (running) {
    /* ── events ──────────────────────────────────────────────────── */
    while (SDL_PollEvent(&ev)) {
      if (ev.type == SDL_QUIT)
        running = 0;
      if (ev.type == SDL_KEYDOWN) {
        switch (ev.key.keysym.sym) {
        case SDLK_ESCAPE:
        case SDLK_q:
          running = 0;
          break;

        case SDLK_PLUS:
        case SDLK_EQUALS:
          sim.sweeps_per_frame++;
          if (sim.sweeps_per_frame > 200)
            sim.sweeps_per_frame = 200;
          break;
        case SDLK_MINUS:
          sim.sweeps_per_frame--;
          if (sim.sweeps_per_frame < 1)
            sim.sweeps_per_frame = 1;
          break;

        case SDLK_w:
          sim.use_wolff ^= 1;
          sim_reset_accumulators(&sim);
          break;

        case SDLK_h: /* hot start */
          for (int i = 0; i < N; i++)
            spin[i] = rng_spin();
          sim_reset_accumulators(&sim);
          break;
        case SDLK_c: /* cold start */
          for (int i = 0; i < N; i++)
            spin[i] = 1;
          sim_reset_accumulators(&sim);
          break;
        case SDLK_r: /* reset accumulators only */
          sim_reset_accumulators(&sim);
          break;

        case SDLK_UP:
        case SDLK_t:
          sim.T += 0.05;
          if (sim.T > 10.0)
            sim.T = 10.0;
          build_boltz(sim.T);
          sim_reset_accumulators(&sim);
          break;
        case SDLK_DOWN:
          sim.T -= 0.05;
          if (sim.T < 0.1)
            sim.T = 0.1;
          build_boltz(sim.T);
          sim_reset_accumulators(&sim);
          break;

        case SDLK_v: {
          if (!recording) {
            time_t t = time(NULL);
            struct tm *tm = localtime(&t);
            char fname[64];
            strftime(fname, sizeof(fname), "ising_%Y%m%d_%H%M%S.mp4", tm);
            char cmd[256];
            snprintf(cmd, sizeof(cmd),
                     "ffmpeg -y -f rawvideo -pixel_format bgra "
                     "-video_size %dx%d -framerate 60 -i pipe:0 "
                     "-c:v libx264 -preset fast -crf 18 "
                     "-pix_fmt yuv420p %s",
                     WIN_W, WIN_H, fname);
            ffmpeg_pipe = popen(cmd, "w");
            if (ffmpeg_pipe) {
              pixel_buf = malloc(WIN_W * WIN_H * 4);
              recording = 1;
              rec_frames = 0;
              SDL_Log("Recording: %s", fname);
            }
          } else {
            recording = 0;
            free(pixel_buf);
            pixel_buf = NULL;
            pclose(ffmpeg_pipe);
            ffmpeg_pipe = NULL;
            SDL_Log("Recording stopped (%d frames)", rec_frames);
          }
        } break;
        }
      }
      /* scroll wheel → temperature */
      if (ev.type == SDL_MOUSEWHEEL) {
        double dT = (ev.wheel.y > 0) ? 0.05 : -0.05;
        sim.T += dT;
        if (sim.T < 0.1)
          sim.T = 0.1;
        if (sim.T > 10.0)
          sim.T = 10.0;
        build_boltz(sim.T);
        sim_reset_accumulators(&sim);
      }
    }

    /* ── physics ─────────────────────────────────────────────────── */
    for (int sw = 0; sw < sim.sweeps_per_frame; sw++) {
      if (sim.use_wolff)
        wolff_step(sim.T);
      else
        metropolis_sweep();
      sim.total_sweeps++;
    }
    measure(&sim);

    /* ── render lattice ──────────────────────────────────────────── */
    update_pixels();
    SDL_UpdateTexture(lattice_tex, NULL, pixels, L * 4);

    set_color(rend, 5, 5, 12, 255);
    SDL_RenderClear(rend);

    /* scale lattice to sim area */
    SDL_Rect dst = {0, 0, SIM_W, WIN_H};
    SDL_RenderCopy(rend, lattice_tex, NULL, &dst);

    /* overlay: T_c line label */
    {
      char tbuf[32];
      snprintf(tbuf, sizeof(tbuf), "L=%d  T_c=%.4f", L, TC);
      draw_text(rend, font_sm, tbuf, 6, 6, 180, 180, 100);
      snprintf(tbuf, sizeof(tbuf), "%s  %d sw/fr",
               sim.use_wolff ? "Wolff" : "Metropolis", sim.sweeps_per_frame);
      draw_text(rend, font_sm, tbuf, 6, 20, 140, 140, 160);
    }

    /* FPS */
    {
      Uint32 now = SDL_GetTicks();
      double fps = 1000.0 / (now - last_ticks + 1);
      last_ticks = now;
      char fbuf[32];
      snprintf(fbuf, sizeof(fbuf), "%.0f fps", fps);
      draw_text(rend, font_sm, fbuf, SIM_W - 60, WIN_H - 18, 80, 80, 100);
    }

    /* panel */
    draw_panel(rend, font_lg, font_sm, &sim, recording, rec_frames);

    SDL_RenderPresent(rend);

    /* ── capture frame ───────────────────────────────────────────── */
    if (recording && ffmpeg_pipe && pixel_buf) {
      SDL_RenderReadPixels(rend, NULL, SDL_PIXELFORMAT_BGRA32, pixel_buf,
                           WIN_W * 4);
      fwrite(pixel_buf, 4, WIN_W * WIN_H, ffmpeg_pipe);
      rec_frames++;
    }
  }

  /* cleanup */
  if (recording && ffmpeg_pipe) {
    pclose(ffmpeg_pipe);
  }
  free(pixel_buf);
  TTF_CloseFont(font_lg);
  TTF_CloseFont(font_sm);
  TTF_Quit();
  SDL_DestroyTexture(lattice_tex);
  SDL_DestroyRenderer(rend);
  SDL_DestroyWindow(win);
  SDL_Quit();
  return 0;
}
