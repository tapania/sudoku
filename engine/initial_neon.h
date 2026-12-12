// Initial propagation on AArch64. At the root all nine boxes are dirty.
// After a guess most groups have only one changed box, so recursive
// propagation keeps the scalar queue and the ordinary State layout.
#include <arm_neon.h>

typedef uint32x4_t Vec;
typedef struct { Triple row[3][12]; } InitialBoxes;
typedef struct { Vec forward, reverse; } InitialBands;

// Group g holds box (i, i+g mod 3) in lane i. Lane 3 is an unconstrained
// dummy box. Every sweep visits the same groups in the same order as search.
static inline unsigned initial_index(unsigned k) {
    unsigned i = k/3, j = k%3;
    return 4*((j + 3 - i)%3) + i;
}

// Pre-rotate the two sets of offsets by +i and -i in lane i. Then
// projecting at i+g uses a uniform rotation by g in every lane.
// vshl uses negative counts for right shifts. Reverse on the way out.
static inline Vec align_offsets(Vec x, int reverse) {
    int32x4_t offsets = reverse ? (int32x4_t){0,20,10,0} : (int32x4_t){0,10,20,0};
    return (vshlq_u32(x, offsets) | vshlq_u32(x, offsets - vdupq_n_s32(30))) &
           vdupq_n_u32(FULL);
}

static inline InitialBands pack_bands(const Band *b) {
    Vec f = {b[0] & FULL, b[1] & FULL, b[2] & FULL, FULL};
    Vec r = {b[0] >> 30, b[1] >> 30, b[2] >> 30, FULL};
    return (InitialBands){align_offsets(f, 0), align_offsets(r, 1)};
}

static inline void unpack_bands(Band *b, InitialBands v) {
    Vec f = align_offsets(v.forward, 1), r = align_offsets(v.reverse, 0);
    for (unsigned i=0; i<3; i++) b[i] = f[i] | ((Band)r[i] << 30);
}

// Both rotations below take a group offset modulo three, including 3=0.
// Rotate within 30 bits. Callers mask off the two high bits.
static inline Vec rotate_lines(Vec x, unsigned g) {
    if (g == 1) return vsliq_n_u32(x >> 20, x, 10);
    if (g == 2) return vsliq_n_u32(x >> 10, x, 20);
    return x;
}

// Move stack i+g to lane i for projection, and back for feedback.
static inline Vec rotate_boxes(Vec x, unsigned g) {
    if (g == 1) return __builtin_shufflevector(x, x, 1,2,0,3);
    if (g == 2) return __builtin_shufflevector(x, x, 2,0,1,3);
    return x;
}

static inline Vec vec_project(InitialBands b, unsigned g) {
    return (rotate_lines(b.forward, g) | rotate_lines(b.reverse, 3-g)) & vdupq_n_u32(FULL);
}

static inline Vec vec_others(Vec x) {
    return rotate_lines(x, 1) | rotate_lines(x, 2);
}

static inline Vec vec_fold(Vec x) {
    return (x | (x >> 10) | (x >> 20)) & vdupq_n_u32(ALL);
}

static inline Vec vec_present(Vec x) {
    return (x + vdupq_n_u32(FULL)) & vdupq_n_u32(ONE << 9);
}

static inline Vec occupied(Vec x) {
    Vec flags = vec_present(x);
    return flags - (flags >> 9);
}

static inline Vec forced_digits(Vec x, Vec repeated) {
    Vec many = x & (x + vdupq_n_u32(FULL));
    return x & ~(occupied(many) & repeated);
}

static inline Vec vec_capacity(Vec x) {
    Vec others = vec_others(x);
    Vec remaining = x & ~others;
    remaining &= remaining + vdupq_n_u32(FULL);
    remaining &= remaining + vdupq_n_u32(FULL);
    return x & ~(others & occupied(remaining));
}

#ifdef SUDOKU_EVENTS
static inline unsigned active_lanes(Vec x) {
    return -vaddvq_u32(vcgtq_u32(x, vdupq_n_u32(0)));
}
#endif

static __attribute__((always_inline)) inline int initial_group(
        InitialBoxes *boxes, InitialBands *h, InitialBands *v, unsigned g, Vec *changes) {
    Vec rows = vec_project(*h, g);
    Vec cols = rotate_boxes(vec_project(*v, 3-g), g);
    Vec a0 = vld1q_u32(boxes->row[0] + 4*g);
    Vec b0 = vld1q_u32(boxes->row[1] + 4*g);
    Vec c0 = vld1q_u32(boxes->row[2] + 4*g);
    Vec a = a0 & cols & ((rows & vdupq_n_u32(ALL)) * vdupq_n_u32(ONE));
    Vec b = b0 & cols & (((rows >> 10) & vdupq_n_u32(ALL)) * vdupq_n_u32(ONE));
    Vec c = c0 & cols & ((rows >> 20) * vdupq_n_u32(ONE));
    Vec delta = (a ^ a0) | (b ^ b0) | (c ^ c0);
#ifdef SUDOKU_EVENTS
    events[VISITS] += 3;
    events[UNCHANGED] += 3 - active_lanes(delta);
    events[LOCAL_PASSES] += active_lanes(delta);
#endif
    if (!vmaxvq_u32(delta)) return 1;

    // Unchanged lanes must skip singles even when a sibling needs work.
    // Otherwise an extra pass could change the subsequent search order.
    Vec same = vceqzq_u32(delta);
    Vec repeated = (a & b) | ((a | b) & c) | vec_others(a | b | c);
    Vec x = forced_digits(a, repeated) & ~same;
    Vec y = forced_digits(b, repeated) & ~same;
    Vec z = forced_digits(c, repeated) & ~same;
    Vec forced = x | y | z;
    Vec keep = ~(forced | vec_others(forced));
    a = x | (a & keep & ~occupied(x));
    b = y | (b & keep & ~occupied(y));
    c = z | (c & keep & ~occupied(z));
    Vec u = a | b | c;
    Vec cells = vec_present(a) & vec_present(b) & vec_present(c);
    if (vmaxvq_u32((cells ^ vdupq_n_u32(ONE << 9)) | (vec_fold(u) ^ vdupq_n_u32(ALL))))
        return 0;
    vst1q_u32(boxes->row[0] + 4*g, a);
    vst1q_u32(boxes->row[1] + 4*g, b);
    vst1q_u32(boxes->row[2] + 4*g, c);

    Vec rh = vec_capacity(vec_fold(a) | (vec_fold(b) << 10) | (vec_fold(c) << 20));
    Vec cv = vec_capacity(u);
    *changes |= (rows ^ rh) | (cols ^ cv);
#ifdef SUDOKU_EVENTS
    record_group(active_lanes(delta));
    events[BAND_UPDATES] += active_lanes(rows ^ rh) + active_lanes(cols ^ cv);
#endif
    h->forward &= rotate_lines(rh, 3-g);
    h->reverse &= rotate_lines(rh, g);
    cv = rotate_boxes(cv, 3-g);
    v->forward &= rotate_lines(cv, g);
    v->reverse &= rotate_lines(cv, 3-g);
    return 1;
}

// A changed band can affect any group. Sweep until no band loses a bit.
static __attribute__((always_inline)) inline int initial_propagate(State *s, InitialBoxes *boxes) {
    InitialBands h = pack_bands(s->band), v = pack_bands(s->band + 3);
    for (;;) {
        COUNT(SWEEPS);
        Vec changes = vdupq_n_u32(0);
        if (!initial_group(boxes, &h, &v, 0, &changes) ||
            !initial_group(boxes, &h, &v, 1, &changes) ||
            !initial_group(boxes, &h, &v, 2, &changes)) return 0;
        if (!vmaxvq_u32(changes)) break;
    }
    unpack_bands(s->band, h);
    unpack_bands(s->band + 3, v);
    for (unsigned k=0; k<9; k++)
        for (unsigned r=0; r<3; r++)
            s->box[k].row[r] = boxes->row[r][initial_index(k)];
    return 1;
}
