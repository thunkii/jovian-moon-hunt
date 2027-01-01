/* Catalog irregulars: fourth-order Yoshida in ICRF, AU and TDB days.
 * Outer bodies interact; moons are independent test particles relative to
 * the Jupiter system barycenter, sharing the tides and Galilean ephemeris.
 */
#include <math.h>
#include <stdlib.h>

#define AU_KM 149597870.7
#define NB 5  /* 0=Sun+Inner, 1=JupSys, 2=Saturn, 3=Uranus, 4=Neptune */
#define NG 4  /* 0=Io, 1=Europa, 2=Ganymede, 3=Callisto */
#define N_OUT_IRR 19

static const double RAD_JUP_KM = 71492.0;
static const double COS_E = 0.9174820620691818;
static const double SIN_E = 0.3977771559319137;
static const double Y4_C1 = 0.67560359597982881702;
static const double Y4_C2 = -0.17560359597982881702;
static const double Y4_D1 = 1.35120719195965763405;
static const double Y4_D2 = -1.70241438391931526809;
static const double RAD2DEG = 57.2957795130823208768;

typedef struct {
    double r[3], v[3], a[3], gm;
} Body;

typedef struct {
    double d[4][3];
    double indir[3];
} TideState;

typedef struct {
    double gan[3], cal[3], jup_ie[3];
} GalPos;

typedef struct {
    GalPos pos;
    TideState tide;
} SubStage;

typedef struct {
    double pole[3], e1[3], e2[3];
    double j2r2_ie, j2r2_quad, j4r4_jup;
    double gm_jup_sys, gm_jup_ie;
    double g_gm[NG], g_a[NG], g_th0[NG], g_n[NG];
    double p0[4][3], p1[4][3];
    double t_gm[4];
} SysCtx;

static inline void fill_tide4(const SysCtx *ctx, double frac, TideState *ts) {
    double omf = 1.0 - frac;
    double ix = 0.0, iy = 0.0, iz = 0.0;
    for (int j = 0; j < 4; j++) {
        double d0 = omf * ctx->p0[j][0] + frac * ctx->p1[j][0];
        double d1 = omf * ctx->p0[j][1] + frac * ctx->p1[j][1];
        double d2 = omf * ctx->p0[j][2] + frac * ctx->p1[j][2];
        ts->d[j][0] = d0; ts->d[j][1] = d1; ts->d[j][2] = d2;
        double dd = d0 * d0 + d1 * d1 + d2 * d2;
        double gd = ctx->t_gm[j] / (dd * sqrt(dd));
        ix -= gd * d0; iy -= gd * d1; iz -= gd * d2;
    }
    ts->indir[0] = ix; ts->indir[1] = iy; ts->indir[2] = iz;
}

static inline void add_tide4(const SysCtx *ctx, const TideState *ts, const double *r, double *acc) {
    for (int j = 0; j < 4; j++) {
        double b0 = ts->d[j][0] - r[0];
        double b1 = ts->d[j][1] - r[1];
        double b2 = ts->d[j][2] - r[2];
        double bb = b0 * b0 + b1 * b1 + b2 * b2;
        double gb = ctx->t_gm[j] / (bb * sqrt(bb));
        acc[0] += gb * b0; acc[1] += gb * b1; acc[2] += gb * b2;
    }
    acc[0] += ts->indir[0]; acc[1] += ts->indir[1]; acc[2] += ts->indir[2];
}

static inline void jup_oblate_fast(const SysCtx *ctx, const double *dr, double inv_r2, double f, double j2r2, double *acc) {
    double z = dr[0] * ctx->pole[0] + dr[1] * ctx->pole[1] + dr[2] * ctx->pole[2];
    double z2 = z * z * inv_r2;
    double c2 = 1.5 * j2r2 * inv_r2;
    double u2 = c2 * (1.0 - 5.0 * z2);
    double c4 = -0.625 * ctx->j4r4_jup * inv_r2 * inv_r2;
    double u4 = c4 * (3.0 - 42.0 * z2 + 63.0 * z2 * z2);
    double u = u2 + u4;
    double pz = 2.0 * c2 + c4 * (12.0 - 28.0 * z2);
    acc[0] += f * (u * dr[0] + pz * z * ctx->pole[0]);
    acc[1] += f * (u * dr[1] + pz * z * ctx->pole[1]);
    acc[2] += f * (u * dr[2] + pz * z * ctx->pole[2]);
}

static void outer_acc(Body B[NB]) {
    for (int i = 0; i < NB; i++) B[i].a[0] = B[i].a[1] = B[i].a[2] = 0.0;
    for (int i = 0; i < NB; i++) {
        for (int j = i + 1; j < NB; j++) {
            double dx = B[j].r[0] - B[i].r[0];
            double dy = B[j].r[1] - B[i].r[1];
            double dz = B[j].r[2] - B[i].r[2];
            double r2 = dx * dx + dy * dy + dz * dz;
            double inv_r3 = 1.0 / (r2 * sqrt(r2));
            double gi = B[j].gm * inv_r3, gj = B[i].gm * inv_r3;
            B[i].a[0] += gi * dx; B[i].a[1] += gi * dy; B[i].a[2] += gi * dz;
            B[j].a[0] -= gj * dx; B[j].a[1] -= gj * dy; B[j].a[2] -= gj * dz;
        }
    }
}

static void outer_step_y4(Body B[NB], double h) {
    double cs[4] = {Y4_C1, Y4_C2, Y4_C2, Y4_C1};
    double ds[3] = {Y4_D1, Y4_D2, Y4_D1};
    for (int s = 0; s < 3; s++) {
        double dt = cs[s] * h;
        for (int i = 0; i < NB; i++)
            for (int k = 0; k < 3; k++) B[i].r[k] += dt * B[i].v[k];
        outer_acc(B);
        double dv = ds[s] * h;
        for (int i = 0; i < NB; i++)
            for (int k = 0; k < 3; k++) B[i].v[k] += dv * B[i].a[k];
    }
    double dt = cs[3] * h;
    for (int i = 0; i < NB; i++)
        for (int k = 0; k < 3; k++) B[i].r[k] += dt * B[i].v[k];
}

static inline void gancal_positions(const SysCtx *ctx, double t, double gan[3], double cal[3], double jup_ie[3]) {
    double th_g = ctx->g_th0[2] + ctx->g_n[2] * t;
    double cg = cos(th_g), sg = sin(th_g), ag = ctx->g_a[2];
    double gx = ag * (cg * ctx->e1[0] + sg * ctx->e2[0]);
    double gy = ag * (cg * ctx->e1[1] + sg * ctx->e2[1]);
    double gz = ag * (cg * ctx->e1[2] + sg * ctx->e2[2]);

    double th_c = ctx->g_th0[3] + ctx->g_n[3] * t;
    double cc = cos(th_c), sc = sin(th_c), ac = ctx->g_a[3];
    double cx = ac * (cc * ctx->e1[0] + sc * ctx->e2[0]);
    double cy = ac * (cc * ctx->e1[1] + sc * ctx->e2[1]);
    double cz = ac * (cc * ctx->e1[2] + sc * ctx->e2[2]);

    double inv_sys = -1.0 / ctx->gm_jup_sys;
    double wg = ctx->g_gm[2], wc = ctx->g_gm[3];
    jup_ie[0] = (wg * gx + wc * cx) * inv_sys;
    jup_ie[1] = (wg * gy + wc * cy) * inv_sys;
    jup_ie[2] = (wg * gz + wc * cz) * inv_sys;
    gan[0] = gx + jup_ie[0]; gan[1] = gy + jup_ie[1]; gan[2] = gz + jup_ie[2];
    cal[0] = cx + jup_ie[0]; cal[1] = cy + jup_ie[1]; cal[2] = cz + jup_ie[2];
}

static inline void fill_subtable(const SysCtx *ctx, double t_base, double hs, double inv_h_out, int ns,
                                 SubStage st[][3], GalPos pos[]) {
    double s1 = Y4_C1 * hs;
    double s2 = (Y4_C1 + Y4_C2) * hs;
    double s3 = (Y4_C1 + 2.0 * Y4_C2) * hs;
    for (int sb = 0; sb <= ns; sb++) {
        double t_rel = sb * hs;
        gancal_positions(ctx, t_base + t_rel, pos[sb].gan, pos[sb].cal, pos[sb].jup_ie);
        if (sb < ns) {
            gancal_positions(ctx, t_base + t_rel + s1, st[sb][0].pos.gan, st[sb][0].pos.cal, st[sb][0].pos.jup_ie);
            fill_tide4(ctx, (t_rel + s1) * inv_h_out, &st[sb][0].tide);
            gancal_positions(ctx, t_base + t_rel + s2, st[sb][1].pos.gan, st[sb][1].pos.cal, st[sb][1].pos.jup_ie);
            fill_tide4(ctx, (t_rel + s2) * inv_h_out, &st[sb][1].tide);
            gancal_positions(ctx, t_base + t_rel + s3, st[sb][2].pos.gan, st[sb][2].pos.cal, st[sb][2].pos.jup_ie);
            fill_tide4(ctx, (t_rel + s3) * inv_h_out, &st[sb][2].tide);
        }
    }
}

static inline void acc_quad(const SysCtx *ctx, const TideState *ts, const double *r, double *acc) {
    double r2 = r[0] * r[0] + r[1] * r[1] + r[2] * r[2];
    double inv_r2 = 1.0 / r2;
    double f = -ctx->gm_jup_sys * inv_r2 * sqrt(inv_r2);
    acc[0] = f * r[0]; acc[1] = f * r[1]; acc[2] = f * r[2];
    jup_oblate_fast(ctx, r, inv_r2, f, ctx->j2r2_quad, acc);
    add_tide4(ctx, ts, r, acc);
}

static inline void acc_gal(const SysCtx *ctx, const GalPos *gp, const TideState *ts, const double *r, double *acc) {
    double dj[3] = {r[0] - gp->jup_ie[0], r[1] - gp->jup_ie[1], r[2] - gp->jup_ie[2]};
    double r2 = dj[0] * dj[0] + dj[1] * dj[1] + dj[2] * dj[2];
    double inv_r2 = 1.0 / r2;
    double f = -ctx->gm_jup_ie * inv_r2 * sqrt(inv_r2);
    acc[0] = f * dj[0]; acc[1] = f * dj[1]; acc[2] = f * dj[2];
    jup_oblate_fast(ctx, dj, inv_r2, f, ctx->j2r2_ie, acc);

    double dg0 = r[0] - gp->gan[0], dg1 = r[1] - gp->gan[1], dg2 = r[2] - gp->gan[2];
    double qg = dg0 * dg0 + dg1 * dg1 + dg2 * dg2;
    double fg = -ctx->g_gm[2] / (qg * sqrt(qg));
    acc[0] += fg * dg0; acc[1] += fg * dg1; acc[2] += fg * dg2;

    double dc0 = r[0] - gp->cal[0], dc1 = r[1] - gp->cal[1], dc2 = r[2] - gp->cal[2];
    double qc = dc0 * dc0 + dc1 * dc1 + dc2 * dc2;
    double fc = -ctx->g_gm[3] / (qc * sqrt(qc));
    acc[0] += fc * dc0; acc[1] += fc * dc1; acc[2] += fc * dc2;

    add_tide4(ctx, ts, r, acc);
}

static inline void y4_quad(const SysCtx *ctx, const TideState ts[3], double r[3], double v[3], double h) {
    double cs[4] = {Y4_C1, Y4_C2, Y4_C2, Y4_C1};
    double ds[3] = {Y4_D1, Y4_D2, Y4_D1};
    double acc[3];
    for (int s = 0; s < 3; s++) {
        double dt = cs[s] * h;
        r[0] += dt * v[0]; r[1] += dt * v[1]; r[2] += dt * v[2];
        acc_quad(ctx, &ts[s], r, acc);
        double dv = ds[s] * h;
        v[0] += dv * acc[0]; v[1] += dv * acc[1]; v[2] += dv * acc[2];
    }
    double dt = cs[3] * h;
    r[0] += dt * v[0]; r[1] += dt * v[1]; r[2] += dt * v[2];
}

static inline void y4_gal_cached(const SysCtx *ctx, const SubStage st[3], double r[3], double v[3], double h) {
    double cs[4] = {Y4_C1, Y4_C2, Y4_C2, Y4_C1};
    double ds[3] = {Y4_D1, Y4_D2, Y4_D1};
    double acc[3];
    for (int s = 0; s < 3; s++) {
        double dt = cs[s] * h;
        r[0] += dt * v[0]; r[1] += dt * v[1]; r[2] += dt * v[2];
        acc_gal(ctx, &st[s].pos, &st[s].tide, r, acc);
        double dv = ds[s] * h;
        v[0] += dv * acc[0]; v[1] += dv * acc[1]; v[2] += dv * acc[2];
    }
    double dt = cs[3] * h;
    r[0] += dt * v[0]; r[1] += dt * v[1]; r[2] += dt * v[2];
}

static inline void y4_gal_live(const SysCtx *ctx, double r[3], double v[3],
                               double t_base, double t_rel, double inv_h_out, double h) {
    double cs[4] = {Y4_C1, Y4_C2, Y4_C2, Y4_C1};
    double ds[3] = {Y4_D1, Y4_D2, Y4_D1};
    double acc[3];
    GalPos gp;
    TideState ts;
    double tt = t_rel;
    for (int s = 0; s < 3; s++) {
        double dt = cs[s] * h;
        r[0] += dt * v[0]; r[1] += dt * v[1]; r[2] += dt * v[2];
        tt += dt;
        gancal_positions(ctx, t_base + tt, gp.gan, gp.cal, gp.jup_ie);
        fill_tide4(ctx, tt * inv_h_out, &ts);
        acc_gal(ctx, &gp, &ts, r, acc);
        double dv = ds[s] * h;
        v[0] += dv * acc[0]; v[1] += dv * acc[1]; v[2] += dv * acc[2];
    }
    double dt = cs[3] * h;
    r[0] += dt * v[0]; r[1] += dt * v[1]; r[2] += dt * v[2];
}

static inline void basis_from_pole(const double z[3], double x[3], double y[3]) {
    /* ascending node of plane normal z on J2000 ecliptic Z=(0,0,1) */
    double nx = -z[1], ny = z[0];
    double nm = sqrt(nx * nx + ny * ny);
    if (nm > 1e-12) {
        x[0] = nx / nm; x[1] = ny / nm; x[2] = 0.0;
    } else {
        x[0] = 1.0; x[1] = 0.0; x[2] = 0.0;
    }
    y[0] = z[1] * x[2] - z[2] * x[1];
    y[1] = z[2] * x[0] - z[0] * x[2];
    y[2] = z[0] * x[1] - z[1] * x[0];
}

static inline void icrf_to_ecl(const double a[3], double b[3]) {
    b[0] = a[0];
    b[1] = COS_E * a[1] + SIN_E * a[2];
    b[2] = -SIN_E * a[1] + COS_E * a[2];
}

static inline void osc_in_frame(const double r[3], const double v[3], double mu,
                                const double ex[3], const double ey[3], const double ez[3],
                                double *a_mkm, double *ecc, double *inc_deg, double *om_deg, double *w_deg) {
    double rx = r[0] * ex[0] + r[1] * ex[1] + r[2] * ex[2];
    double ry = r[0] * ey[0] + r[1] * ey[1] + r[2] * ey[2];
    double rz = r[0] * ez[0] + r[1] * ez[1] + r[2] * ez[2];
    double vx = v[0] * ex[0] + v[1] * ex[1] + v[2] * ex[2];
    double vy = v[0] * ey[0] + v[1] * ey[1] + v[2] * ey[2];
    double vz = v[0] * ez[0] + v[1] * ez[1] + v[2] * ez[2];

    double rn = sqrt(rx * rx + ry * ry + rz * rz);
    double v2 = vx * vx + vy * vy + vz * vz;
    double rv = rx * vx + ry * vy + rz * vz;
    double inv_a = 2.0 / rn - v2 / mu;
    *a_mkm = (inv_a > 1e-9) ? (1.0 / inv_a) * AU_KM / 1e6 : 1e9;

    double hx = ry * vz - rz * vy;
    double hy = rz * vx - rx * vz;
    double hz = rx * vy - ry * vx;
    double h = sqrt(hx * hx + hy * hy + hz * hz);
    double ci = (h > 1e-18) ? hz / h : 1.0;
    if (ci > 1.0) ci = 1.0;
    if (ci < -1.0) ci = -1.0;
    *inc_deg = acos(ci) * RAD2DEG;

    double c1 = v2 - mu / rn;
    double exv = (c1 * rx - rv * vx) / mu;
    double eyv = (c1 * ry - rv * vy) / mu;
    double ezv = (c1 * rz - rv * vz) / mu;
    double e = sqrt(exv * exv + eyv * eyv + ezv * ezv);
    *ecc = e;

    double nx = -hy, ny = hx;
    double n = sqrt(nx * nx + ny * ny);
    double om = 0.0, w = 0.0;
    if (n > 1e-14) {
        om = atan2(ny, nx) * RAD2DEG;
        if (om < 0.0) om += 360.0;
        if (e > 1e-10) {
            double cw = (nx * exv + ny * eyv) / (n * e);
            if (cw > 1.0) cw = 1.0;
            if (cw < -1.0) cw = -1.0;
            w = acos(cw) * RAD2DEG;
            if (ezv < 0.0) w = 360.0 - w;
        }
    } else if (e > 1e-10) {
        w = atan2(eyv, exv) * RAD2DEG;
        if (w < 0.0) w += 360.0;
    }
    *om_deg = om;
    *w_deg = w;
}

static inline double wrap_delta(double d) {
    while (d > 180.0) d -= 360.0;
    while (d < -180.0) d += 360.0;
    return d;
}

typedef struct {
    int ns, lo_cnt, hi_cnt;
    double a_sum, e_sum, ie_sum, ij_sum, hk_sum;
    double e_min, e_max, ie_min, ie_max, ij_min, ij_max;
    double q_min, Q_max, w_min, w_max, min_jup;
    double prev_Om, prev_w, dOm_tot, dw_tot;
} Stats;

/* Advance the private copy of the input states in place. Return 0 on success,
 * a 1-based moon index for an invalid trajectory, or -1 for allocation failure. */
int run_irregular_mean(
    int np, double years,
    const double outer[NB][7], const double basis[3][3], const double gal[NG][4],
    double j2r2_jup, double j4r4_jup,
    double states[][2][3], double out_stats[][N_OUT_IRR]
) {
    SysCtx ctx;
    Body B[NB];
    for (int i = 0; i < NB; i++) {
        B[i].gm = outer[i][0];
        for (int k = 0; k < 3; k++) {
            B[i].r[k] = outer[i][1 + k];
            B[i].v[k] = outer[i][4 + k];
        }
    }
    for (int k = 0; k < 3; k++) {
        ctx.pole[k] = basis[0][k];
        ctx.e1[k] = basis[1][k];
        ctx.e2[k] = basis[2][k];
    }
    double rings = 0.0;
    for (int g = 0; g < NG; g++) {
        ctx.g_gm[g] = gal[g][0];
        ctx.g_a[g] = gal[g][1];
        ctx.g_th0[g] = gal[g][2];
        ctx.g_n[g] = gal[g][3];
        rings += ctx.g_gm[g] * (ctx.g_a[g] * ctx.g_a[g]);
    }
    ctx.gm_jup_sys = B[1].gm;
    ctx.gm_jup_ie = ctx.gm_jup_sys - ctx.g_gm[2] - ctx.g_gm[3];
    ctx.j2r2_ie = j2r2_jup + (ctx.g_gm[0] * ctx.g_a[0] * ctx.g_a[0]
                             + ctx.g_gm[1] * ctx.g_a[1] * ctx.g_a[1]) / (2.0 * ctx.gm_jup_ie);
    ctx.j2r2_quad = j2r2_jup + rings / (2.0 * ctx.gm_jup_sys);
    ctx.j4r4_jup = j4r4_jup;

    int tidx[4] = {0, 2, 3, 4};
    for (int j = 0; j < 4; j++) ctx.t_gm[j] = B[tidx[j]].gm;

    Stats *stats = calloc(np, sizeof(Stats));
    if (!stats) return -1;
    for (int p = 0; p < np; p++) {
        Stats *s = &stats[p];
        s->e_min = s->ie_min = s->ij_min = s->q_min = s->w_min = s->min_jup = INFINITY;
    }

    const double h_out = 2.0;
    const int samp_every = 2;
    long nsteps = (long)llround(years * 365.25 / h_out);
    double inv_h_out = 1.0 / h_out;
    double r_gal2 = (12.0e6 / AU_KM) * (12.0e6 / AU_KM);
    double r_mid2 = (7.0e6 / AU_KM) * (7.0e6 / AU_KM);
    double r_micro2 = (4.0e6 / AU_KM) * (4.0e6 / AU_KM);
    double r_moon_m2 = (0.35e6 / AU_KM) * (0.35e6 / AU_KM);
    double r_esc = 150.0e6 / AU_KM;

    /* Use all four Galilean rings at >=12 Mkm. Inside, resolve Ganymede
     * and Callisto at 1 d, 0.5 d inside 7 Mkm, another 16x finer near
     * Jupiter (<4 Mkm) or either resolved moon (<350,000 km). */
    enum { n_sub = 4, n_mid = 2 };
    double hs_fine = h_out / n_sub;
    double hs_mid = h_out / n_mid;
    SubStage mid_st[n_mid][3], fine_st[n_sub][3];
    GalPos mid_pos[n_mid + 1], fine_pos[n_sub + 1];
    TideState outer_ts[3];

    double ex_ecl[3] = {1.0, 0.0, 0.0}, ey_ecl[3] = {0.0, 1.0, 0.0}, ez_ecl[3] = {0.0, 0.0, 1.0};

    for (long step = 0; step < nsteps; step++) {
        double t_base = step * h_out;
        for (int j = 0; j < 4; j++)
            for (int k = 0; k < 3; k++) ctx.p0[j][k] = B[tidx[j]].r[k] - B[1].r[k];
        outer_step_y4(B, h_out);
        for (int j = 0; j < 4; j++)
            for (int k = 0; k < 3; k++) ctx.p1[j][k] = B[tidx[j]].r[k] - B[1].r[k];

        fill_tide4(&ctx, Y4_C1, &outer_ts[0]);
        fill_tide4(&ctx, Y4_C1 + Y4_C2, &outer_ts[1]);
        fill_tide4(&ctx, Y4_C1 + 2.0 * Y4_C2, &outer_ts[2]);

        int mid_ready = 0, fine_ready = 0;
        /* Match the catalog sampling times: 2 d, 6 d, ..., 365250 d. */
        int do_samp = (step % samp_every == 0);
        double ex_j[3], ey_j[3], ez_j[3];
        if (do_samp) {
            double rj[3], vj[3], rj_e[3], vj_e[3];
            for (int k = 0; k < 3; k++) { rj[k] = B[1].r[k] - B[0].r[k]; vj[k] = B[1].v[k] - B[0].v[k]; }
            icrf_to_ecl(rj, rj_e); icrf_to_ecl(vj, vj_e);
            double hx = rj_e[1] * vj_e[2] - rj_e[2] * vj_e[1];
            double hy = rj_e[2] * vj_e[0] - rj_e[0] * vj_e[2];
            double hz = rj_e[0] * vj_e[1] - rj_e[1] * vj_e[0];
            double hm = sqrt(hx * hx + hy * hy + hz * hz);
            ez_j[0] = hx / hm; ez_j[1] = hy / hm; ez_j[2] = hz / hm;
            basis_from_pole(ez_j, ex_j, ey_j);
        }

        for (int p = 0; p < np; p++) {
            Stats *s = &stats[p];
            double *r = states[p][0], *v = states[p][1];
            double mx = r[0] + 0.5 * h_out * v[0];
            double my = r[1] + 0.5 * h_out * v[1];
            double mz = r[2] + 0.5 * h_out * v[2];
            double rm2 = mx * mx + my * my + mz * mz;

            if (rm2 >= r_gal2) {
                y4_quad(&ctx, outer_ts, r, v, h_out);
            } else {
                int use_fine = (rm2 < r_mid2);
                int ns_sub = use_fine ? n_sub : n_mid;
                double hs = use_fine ? hs_fine : hs_mid;
                SubStage (*st)[3] = use_fine ? fine_st : mid_st;
                GalPos *pos = use_fine ? fine_pos : mid_pos;
                if (use_fine && !fine_ready) { fill_subtable(&ctx, t_base, hs_fine, inv_h_out, n_sub, fine_st, fine_pos); fine_ready = 1; }
                if (!use_fine && !mid_ready) { fill_subtable(&ctx, t_base, hs_mid, inv_h_out, n_mid, mid_st, mid_pos); mid_ready = 1; }

                double hm = hs / 16.0;
                for (int sb = 0; sb < ns_sub; sb++) {
                    const GalPos *gp0 = &pos[sb];
                    double djx = r[0] - gp0->jup_ie[0], djy = r[1] - gp0->jup_ie[1], djz = r[2] - gp0->jup_ie[2];
                    double dgx = r[0] - gp0->gan[0], dgy = r[1] - gp0->gan[1], dgz = r[2] - gp0->gan[2];
                    double dcx = r[0] - gp0->cal[0], dcy = r[1] - gp0->cal[1], dcz = r[2] - gp0->cal[2];
                    int micro = (djx*djx+djy*djy+djz*djz < r_micro2) ||
                                (dgx*dgx+dgy*dgy+dgz*dgz < r_moon_m2) ||
                                (dcx*dcx+dcy*dcy+dcz*dcz < r_moon_m2);
                    if (!micro) {
                        y4_gal_cached(&ctx, st[sb], r, v, hs);
                    } else {
                        double t_rel = sb * hs;
                        for (int mc = 0; mc < 16; mc++) {
                            y4_gal_live(&ctx, r, v, t_base, t_rel + mc * hm, inv_h_out, hm);
                        }
                    }
                }
            }

            double r_new = sqrt(r[0]*r[0] + r[1]*r[1] + r[2]*r[2]);
            double r_mkm = r_new * AU_KM / 1e6;
            if (r_mkm < s->min_jup) s->min_jup = r_mkm;
            if (!isfinite(r_new) || r_new > r_esc || r_new * AU_KM < RAD_JUP_KM) {
                free(stats);
                return p + 1;
            }

            if (do_samp) {
                double re[3], ve[3];
                icrf_to_ecl(r, re); icrf_to_ecl(v, ve);
                double a, e, ie, ome, we, aj, ej, ij, omj, wj;
                osc_in_frame(re, ve, ctx.gm_jup_sys, ex_ecl, ey_ecl, ez_ecl, &a, &e, &ie, &ome, &we);
                osc_in_frame(re, ve, ctx.gm_jup_sys, ex_j, ey_j, ez_j, &aj, &ej, &ij, &omj, &wj);
                if (!(a > 0.0 && a < 100.0 && e < 1.0)) {
                    free(stats);
                    return p + 1;
                }
                s->a_sum += a; s->e_sum += e;
                s->ie_sum += ie; s->ij_sum += ij;
                s->hk_sum += sqrt(1.0 - e * e) * cos(ij / RAD2DEG);
                if (e < s->e_min) s->e_min = e;
                if (e > s->e_max) s->e_max = e;
                if (ie < s->ie_min) s->ie_min = ie;
                if (ie > s->ie_max) s->ie_max = ie;
                if (ij < s->ij_min) s->ij_min = ij;
                if (ij > s->ij_max) s->ij_max = ij;
                double q = a * (1.0 - e), Q = a * (1.0 + e);
                if (q < s->q_min) s->q_min = q;
                if (Q > s->Q_max) s->Q_max = Q;
                if (wj < s->w_min) s->w_min = wj;
                if (wj > s->w_max) s->w_max = wj;
                if (wj > 15.0 && wj < 165.0) s->lo_cnt++;
                if (wj > 195.0 && wj < 345.0) s->hi_cnt++;
                if (s->ns > 0) {
                    s->dOm_tot += wrap_delta(omj - s->prev_Om);
                    s->dw_tot += wrap_delta(wj - s->prev_w);
                }
                s->prev_Om = omj;
                s->prev_w = wj;
                s->ns++;
            }
        }
    }

    for (int p = 0; p < np; p++) {
        double *o = out_stats[p];
        Stats *s = &stats[p];
        int n = s->ns;
        o[0] = s->a_sum / n;
        o[1] = s->e_sum / n;
        o[2] = s->e_min;
        o[3] = s->e_max;
        o[4] = s->ie_sum / n;
        o[5] = s->ie_min;
        o[6] = s->ie_max;
        o[7] = s->ij_sum / n;
        o[8] = s->ij_min;
        o[9] = s->ij_max;
        o[10] = s->q_min;
        o[11] = s->Q_max;
        o[12] = s->hk_sum / n;
        o[13] = s->w_min;
        o[14] = s->w_max;
        int best_l = (s->lo_cnt > s->hi_cnt) ? s->lo_cnt : s->hi_cnt;
        o[15] = (double)best_l / n;
        o[16] = s->dOm_tot;
        o[17] = s->dw_tot;
        o[18] = s->min_jup;
    }
    free(stats);
    return 0;
}
