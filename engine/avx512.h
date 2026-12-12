// Specialize operations that span the whole board. Individual box visits
// during search still use the scalar queue and the ordinary State layout.
#include <immintrin.h>

_Static_assert(sizeof(Box) == 3 * sizeof(Triple), "AVX-512 expects contiguous box rows");
typedef uint32_t Lanes16 __attribute__((vector_size(64)));
typedef uint32_t Lanes8 __attribute__((vector_size(32)));

static inline Lanes16 fold16(Lanes16 x) {
    return (x | (x >> 10) | (x >> 20)) & ALL;
}

// Gather the same position in all nine boxes. Only the low byte of
// each 32-bit lane is written. Positions 64..80 come from the second
// input, whose masked load never reads beyond the puzzle.
static inline Lanes16 clues_at(__m512i lo, __m512i hi, unsigned offset) {
    Lanes16 index = (Lanes16){0,3,6,27,30,33,54,57,60} + offset;
    return (Lanes16)_mm512_maskz_permutex2var_epi8(
        0x1111111111111111ULL, lo, (__m512i)index, hi);
}

static inline Lanes16 clue_row(__m512i lo, __m512i hi, unsigned r) {
    Lanes16 a = clues_at(lo, hi, 9*r);
    Lanes16 b = clues_at(lo, hi, 9*r+1);
    Lanes16 c = clues_at(lo, hi, 9*r+2);
    Lanes16 ones = (Lanes16)_mm512_set1_epi32(1);
    // A blank sets the bit just below its lane. The final mask removes it.
    return (((ones << a) | ((ones << 10) << b) | ((ones << 20) << c)) >> 1) & FULL;
}

static inline Lanes16 fill_blanks(Lanes16 clues) {
    Lanes16 flags = (clues + FULL) & (ONE << 9);
    return clues | (FULL ^ (flags - (flags >> 9)));
}

static inline Lanes16 other_lines16(Lanes16 x) {
    return ((x >> 10) | (x << 10) | (x >> 20) | (x << 20)) & FULL;
}

// Each vector below holds three horizontal bands followed by three
// vertical stacks. The last two lanes are unused. The arguments contain
// one entry per box in reading order, first horizontal and then vertical.
typedef struct { Lanes8 first, middle, last; } BoxGroups;

static inline BoxGroups group_boxes(Lanes16 h, Lanes16 v) {
    return (BoxGroups){
        __builtin_shufflevector(h,v,0,3,6,16,17,18,0,0),
        __builtin_shufflevector(h,v,1,4,7,19,20,21,0,0),
        __builtin_shufflevector(h,v,2,5,8,22,23,24,0,0)
    };
}

// @step Initialization
static inline int initialize_avx512(State *s, const uint8_t p[81]) {
    __m512i lo = _mm512_loadu_si512(p);
    __m512i hi = _mm512_maskz_loadu_epi8(0x1ffff, p+64);
    if (_mm512_cmpgt_epu8_mask(_mm512_max_epu8(lo,hi), _mm512_set1_epi8(9))) return 0;
    Lanes16 x = clue_row(lo,hi,0), y = clue_row(lo,hi,1), z = clue_row(lo,hi,2);
    Lanes16 a = fill_blanks(x) | 0x80000000u, b = fill_blanks(y), c = fill_blanks(z);

    // Interleave three rows per box into 27 consecutive words. Word 16
    // starts in the middle of box 5. Keep the first-visit flag on row 0.
    Lanes16 ab = __builtin_shufflevector(a,b,0,16,1,17,2,18,3,19,4,20,5,21,6,22,7,23);
    Lanes16 tail = __builtin_shufflevector(a,b,5,21,6,22,7,23,8,24,0,0,0,0,0,0,0,0);
    Lanes16 first = __builtin_shufflevector(ab,c,0,1,16,2,3,17,4,5,18,6,7,19,8,9,20,10);
    Lanes16 last = __builtin_shufflevector(tail,c,1,21,2,3,22,4,5,23,6,7,24,0,0,0,0,0);
    _mm512_storeu_si512(s->box, (__m512i)first);
    _mm512_mask_storeu_epi32((unsigned char *)s->box+64, 0x7ff, (__m512i)last);

    // Combine all three forbidden-line masks before packing the two
    // directions. The middle and last boxes rotate in opposite directions.
    Lanes16 h = other_lines16(fold16(x) | (fold16(y) << 10) | (fold16(z) << 20));
    BoxGroups g = group_boxes(h, other_lines16(x | y | z));
    Lanes8 m = g.middle, t = g.last;
    Lanes8 f = ~(g.first | (m>>10) | (m<<20) | (t>>20) | (t<<10)) & FULL;
    Lanes8 r = ~(g.first | (m>>20) | (m<<10) | (t>>10) | (t<<20)) & FULL;
    __m512i bands = _mm512_or_si512(_mm512_cvtepu32_epi64((__m256i)f),
        _mm512_slli_epi64(_mm512_cvtepu32_epi64((__m256i)r), 30));
    _mm512_mask_storeu_epi64(s->band, 0x3f, bands);
    return 1;
}

// @step Branch selection
static inline Lanes16 repeated16(Lanes16 x) {
    return x & ((x >> 10) | (x >> 20));
}

static inline Lanes16 majority16(Lanes16 a, Lanes16 b, Lanes16 c) {
    return (a & b) | ((a | b) & c);
}

static inline Lanes8 majority8(Lanes8 a, Lanes8 b, Lanes8 c) {
    return (a & b) | ((a | b) & c);
}

// Compute the scalar branch_hints tests for all nine boxes at once.
// Only lanes 0..8 contribute to the six band scores.
static inline BoxGroups hints_avx512(const Box boxes[9]) {
    Lanes16 lo = (Lanes16)_mm512_loadu_si512(boxes);
    Lanes16 hi = (Lanes16)_mm512_maskz_loadu_epi32(0x7ff, (const unsigned char *)boxes+64);
    Lanes16 a = __builtin_shufflevector(lo,hi,0,3,6,9,12,15,18,21,24,0,0,0,0,0,0,0);
    Lanes16 b = __builtin_shufflevector(lo,hi,1,4,7,10,13,16,19,22,25,0,0,0,0,0,0,0);
    Lanes16 c = __builtin_shufflevector(lo,hi,2,5,8,11,14,17,20,23,26,0,0,0,0,0,0,0);
    Lanes16 rows = majority16(fold16(a),fold16(b),fold16(c));
    Lanes16 cols = fold16(repeated16(a | b | c));
    Lanes16 same_col = fold16(majority16(a,b,c));
    Lanes16 same_row = fold16(repeated16(a) | repeated16(b) | repeated16(c));
    Lanes16 odd_col = fold16(a ^ b ^ c);
    Lanes16 odd_row = (a ^ (a>>10) ^ (a>>20)) |
                      (b ^ (b>>10) ^ (b>>20)) |
                      (c ^ (c>>10) ^ (c>>20));
    Lanes16 span = rows & cols;
    return group_boxes((rows & ~same_col) | ((span & odd_col) << 9),
                       (cols & ~same_row) | ((span & odd_row) << 9));
}

static inline Lanes8 nonzero8(Lanes8 x) {
    return (Lanes8)(x != (Lanes8){0});
}

static inline unsigned choose_avx512(const State *s, Band *options) {
    __m512i bands = _mm512_maskz_loadu_epi64(0x3f, s->band);
    Lanes8 width = (Lanes8)_mm512_cvtepi64_epi32(_mm512_popcnt_epi64(bands));
    Lanes8 f = (Lanes8)_mm512_cvtepi64_epi32(bands) & FULL;
    Lanes8 r = (Lanes8)_mm512_cvtepi64_epi32(_mm512_srli_epi64(bands,30));
    Lanes8 u = f | r, a = u & ALL, b = (u >> 10) & ALL, c = u >> 20;
    Lanes8 both = f & r;
    both = (both | (both >> 10) | (both >> 20)) & ALL;
    Lanes8 multi = majority8(a,b,c), choices = both | multi;
    Lanes8 more = (a & b & c) | (both & multi);
    choices &= ~(more & nonzero8(choices & ~more));

    BoxGroups g = hints_avx512(s->box);
    Lanes8 pair = (choices | (choices << 9)) & majority8(g.first,g.middle,g.last);
    Lanes8 one = choices & (g.first | g.middle | g.last);
    Lanes8 two = pair & ALL, partial = pair >> 9, mixed = one & partial;

    // True masks are -1. Add 64 to keep scores nonnegative for unsigned
    // minimum-position, which breaks ties in favor of the earliest band.
    // Valid scores are below 128. Exclude resolved bands and padding.
    Lanes8 links = nonzero8(one) + nonzero8(two) + nonzero8(partial) + nonzero8(mixed);
    Lanes8 cost = (64 + width + (links << 4)) | (~nonzero8(choices) & 128);
    __m128i min = _mm_minpos_epu16(_mm256_cvtepi32_epi16((__m256i)cost));
    unsigned best = _mm_extract_epi16(min,1);
    Lanes8 digits = partial | (choices & ~nonzero8(partial));
    digits = one | (digits & ~nonzero8(one));
    digits = mixed | (digits & ~nonzero8(mixed));
    digits = two | (digits & ~nonzero8(two));
    unsigned d = digits[best];
    *options = s->band[best] & ((d & -d) * (BOTH * ONE));
    return best;
}

// @step Solution extraction
// A single candidate's digit is its bit length. Produce the 27 cells
// of one horizontal band in reading order, first 16 then 11.
static inline __m512i decode_digits(__m512i words, __m512i index, __m512i shift) {
    __m512i aligned = _mm512_srlv_epi32(_mm512_permutexvar_epi32(index, words), shift);
    __m512i digits = _mm512_and_si512(aligned, _mm512_set1_epi32(ALL));
    return _mm512_sub_epi32(_mm512_set1_epi32(32), _mm512_lzcnt_epi32(digits));
}

static inline int extract_avx512(const State *s, uint8_t *out) {
    for (unsigned i=0; i<3; i++) {
        __m512i words = _mm512_maskz_loadu_epi32(0x1ff, s->box + 3*i);
        __m512i many = _mm512_and_si512(words, _mm512_add_epi32(words, _mm512_set1_epi32(FULL)));
        if (_mm512_test_epi32_mask(many, many)) return 0;
        if (!out) continue;
        __m512i first = decode_digits(words,
            _mm512_setr_epi32(0,0,0,3,3,3,6,6,6,1,1,1,4,4,4,7),
            _mm512_setr_epi32(0,10,20,0,10,20,0,10,20,0,10,20,0,10,20,0));
        __m512i last = decode_digits(words,
            _mm512_setr_epi32(7,7,2,2,2,5,5,5,8,8,8,0,0,0,0,0),
            _mm512_setr_epi32(10,20,0,10,20,0,10,20,0,10,20,0,0,0,0,0));
        _mm512_mask_cvtepi32_storeu_epi8(out + 27*i, 0xffff, first);
        _mm512_mask_cvtepi32_storeu_epi8(out + 27*i + 16, 0x7ff, last);
    }
    return 1;
}
