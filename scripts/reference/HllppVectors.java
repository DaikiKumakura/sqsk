// Generates HyperLogLog++ parity vectors with zetasketch (Apache-2.0), used as
// a black-box reference. Hashes are fed through zetasketch's private
// addHash(long) (reflection) so that both sides see identical 64-bit hashes.
// See scripts/reference/gen_hllpp_vectors.sh.
import com.google.zetasketch.HyperLogLogPlusPlus;
import java.lang.reflect.Field;
import java.lang.reflect.Method;
import java.util.HexFormat;

public class HllppVectors {
  static long state;

  static long next() { // SplitMix64, identical to sqsk_hash::SplitMix64
    state += 0x9e3779b97f4a7c15L;
    long z = state;
    z = (z ^ (z >>> 30)) * 0xbf58476d1ce4e5b9L;
    z = (z ^ (z >>> 27)) * 0x94d049bb133111ebL;
    return z ^ (z >>> 31);
  }

  static long hash() {
    long h = next();
    long r = next();
    return Long.remainderUnsigned(r, 8) == 0 ? h >>> (int) Long.remainderUnsigned(r >>> 3, 64) : h;
  }

  static Method addHash;

  static HyperLogLogPlusPlus<Long> build(int p, int sp, long seed, int n) throws Exception {
    state = seed;
    HyperLogLogPlusPlus<Long> s =
        new HyperLogLogPlusPlus.Builder().normalPrecision(p).sparsePrecision(sp).buildForLongs();
    for (int i = 0; i < n; i++) addHash.invoke(s, hash());
    return s;
  }

  static String describe(HyperLogLogPlusPlus<Long> s) throws Exception {
    Field rf = HyperLogLogPlusPlus.class.getDeclaredField("representation");
    rf.setAccessible(true);
    Object repr = rf.get(s);
    String kind = repr.getClass().getSimpleName();
    long est = s.longResult(); // may flush the sparse buffer
    String regs = "";
    if (kind.equals("NormalRepresentation")) {
      Field sf = repr.getClass().getSuperclass().getDeclaredField("state");
      sf.setAccessible(true);
      Object st = sf.get(repr);
      Field df = st.getClass().getDeclaredField("data");
      df.setAccessible(true);
      Object slice = df.get(st);
      byte[] arr = (byte[]) slice.getClass().getMethod("array").invoke(slice);
      int off = (int) slice.getClass().getMethod("arrayOffset").invoke(slice);
      int lim = (int) slice.getClass().getMethod("limit").invoke(slice);
      byte[] b = java.util.Arrays.copyOfRange(arr, off, off + lim);
      regs = HexFormat.of().formatHex(b);
    }
    return String.format("\"repr\":\"%s\",\"estimate\":%d,\"registers\":\"%s\"",
        kind.equals("NormalRepresentation") ? "normal" : "sparse", est, regs);
  }

  public static void main(String[] args) throws Exception {
    addHash = HyperLogLogPlusPlus.class.getDeclaredMethod("addHash", long.class);
    addHash.setAccessible(true);
    int[][] cfgs = {{10, 15}, {12, 17}, {14, 19}, {15, 20}, {11, 11}, {18, 25}};
    int[] sizes = {0, 1, 10, 100, 700, 3000, 20000, 150000};
    StringBuilder out = new StringBuilder("{\"cases\":[\n");
    boolean first = true;
    for (int[] c : cfgs) {
      for (int n : sizes) {
        long seed = 131L * c[0] + 17L * c[1] + 7L * n;
        HyperLogLogPlusPlus<Long> s = build(c[0], c[1], seed, n);
        if (!first) out.append(",\n");
        first = false;
        out.append(String.format("{\"p\":%d,\"sp\":%d,\"seed\":\"%s\",\"n\":%d,%s}",
            c[0], c[1], Long.toUnsignedString(seed), n, describe(s)));
      }
    }
    out.append("\n],\"merges\":[\n");
    int[][] ms = {{12, 17, 300, 500}, {12, 17, 300, 9000}, {10, 15, 30000, 40000}};
    first = true;
    for (int[] m : ms) {
      HyperLogLogPlusPlus<Long> a = build(m[0], m[1], 1, m[2]);
      HyperLogLogPlusPlus<Long> b = build(m[0], m[1], 2, m[3]);
      a.merge(b);
      if (!first) out.append(",\n");
      first = false;
      out.append(String.format("{\"p\":%d,\"sp\":%d,\"na\":%d,\"nb\":%d,%s}", m[0], m[1], m[2], m[3], describe(a)));
    }
    out.append("\n]}");
    System.out.println(out);
  }
}
