// Generates HyperLogLog parity vectors with hash4j (Apache-2.0), used as a
// black-box reference. See scripts/reference/gen_hyperloglog_vectors.sh.
import com.dynatrace.hash4j.distinctcount.HyperLogLog;
import java.util.HexFormat;

public class HyperLogLogVectors {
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

  static HyperLogLog build(int p, long seed, int n) {
    state = seed;
    HyperLogLog s = HyperLogLog.create(p);
    for (int i = 0; i < n; i++) s.add(hash());
    return s;
  }

  static String num(double v) {
    return Double.isInfinite(v) ? "\"inf\"" : Double.toString(v);
  }

  public static void main(String[] args) {
    HexFormat hex = HexFormat.of();
    int[] ps = {3, 4, 8, 11, 14};
    int[] sizes = {0, 1, 7, 100, 3000, 60000, 400000};
    StringBuilder out = new StringBuilder("{\"cases\":[\n");
    boolean first = true;
    for (int p : ps) {
      for (int n : sizes) {
        long seed = 31L * p + 7L * n;
        HyperLogLog s = build(p, seed, n);
        if (!first) out.append(",\n");
        first = false;
        out.append(String.format(
            "{\"p\":%d,\"seed\":\"%s\",\"n\":%d,\"state\":\"%s\",\"corrected_raw\":%s,\"ml\":%s}",
            p, Long.toUnsignedString(seed), n, hex.formatHex(s.getState()),
            num(s.getDistinctCountEstimate(HyperLogLog.CORRECTED_RAW_ESTIMATOR)),
            num(s.getDistinctCountEstimate(HyperLogLog.MAXIMUM_LIKELIHOOD_ESTIMATOR))));
      }
    }
    out.append("\n],\"downsize\":[\n");
    int[][] red = {{14, 11}, {11, 4}, {8, 3}};
    first = true;
    for (int[] r : red) {
      HyperLogLog a = build(r[0], 42, 50000);
      if (!first) out.append(",\n");
      first = false;
      out.append(String.format("{\"p\":%d,\"p2\":%d,\"state\":\"%s\"}", r[0], r[1], hex.formatHex(a.downsize(r[1]).getState())));
    }
    out.append("\n]}");
    System.out.println(out);
  }
}
