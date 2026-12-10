// Count-Min parity vectors from Apache DataSketches Java (org.apache.datasketches.count).
// Items are longs (SQSK element hashes); weights are positive. Prints JSON.
import java.lang.reflect.Constructor;
import java.util.ArrayList;
import java.util.List;
import java.util.SplittableRandom;
import org.apache.datasketches.count.CountMinSketch;

public class CountMinVectors {
  static CountMinSketch make(int hashes, int buckets, long seed) throws Exception {
    // The constructor is package-private in 9.1.0.
    Constructor<CountMinSketch> c = CountMinSketch.class.getDeclaredConstructor(byte.class, int.class, long.class);
    c.setAccessible(true);
    return c.newInstance((byte) hashes, buckets, seed);
  }

  // Zipf-like stream: item k of a fixed universe with weight ~ 1/(k+1).
  static long[][] stream(long seed, int n, int universe) {
    SplittableRandom r = new SplittableRandom(seed);
    long[] items = new long[universe];
    for (int i = 0; i < universe; i++) items[i] = r.nextLong();
    double[] cum = new double[universe];
    double s = 0;
    for (int k = 0; k < universe; k++) { s += 1.0 / (k + 1); cum[k] = s; }
    long[][] ups = new long[n][2];
    for (int i = 0; i < n; i++) {
      double u = r.nextDouble() * s;
      int lo = 0, hi = universe - 1;
      while (lo < hi) { int mid = (lo + hi) >>> 1; if (cum[mid] < u) lo = mid + 1; else hi = mid; }
      ups[i][0] = items[lo];
      ups[i][1] = 1 + r.nextInt(3);
    }
    return ups;
  }

  static String ups(long[][] u) {
    StringBuilder b = new StringBuilder("[");
    for (int i = 0; i < u.length; i++) {
      if (i > 0) b.append(',');
      b.append("[\"").append(Long.toUnsignedString(u[i][0])).append("\",").append(u[i][1]).append(']');
    }
    return b.append(']').toString();
  }

  static String queries(CountMinSketch s, List<Long> q) {
    StringBuilder b = new StringBuilder("[");
    for (int i = 0; i < q.size(); i++) {
      if (i > 0) b.append(',');
      long x = q.get(i);
      b.append("[\"").append(Long.toUnsignedString(x)).append("\",").append(s.getEstimate(x)).append(',')
          .append(s.getUpperBound(x)).append(',').append(s.getLowerBound(x)).append(']');
    }
    return b.append(']').toString();
  }

  public static void main(String[] args) throws Exception {
    long[][] cfg = {{1, 3, 0, 50, 10}, {3, 64, 9001, 2000, 500}, {5, 1000, 42, 20000, 5000},
                    {8, 37, -9223372036854775803L, 5000, 2000}, {127, 7, 123456789, 3000, 300}};
    StringBuilder out = new StringBuilder("{\"cases\":[");
    for (int c = 0; c < cfg.length; c++) {
      int hashes = (int) cfg[c][0], buckets = (int) cfg[c][1];
      long seed = cfg[c][2];
      long[][] u = stream(hashes * 1000L + buckets, (int) cfg[c][3], (int) cfg[c][4]);
      CountMinSketch s = make(hashes, buckets, seed);
      for (long[] p : u) s.update(p[0], p[1]);
      List<Long> q = new ArrayList<>();
      for (long[] p : u) q.add(p[0]);
      SplittableRandom r = new SplittableRandom(seed ^ 77);
      for (int i = 0; i < 200; i++) q.add(r.nextLong());
      if (c > 0) out.append(',');
      out.append("{\"hashes\":").append(hashes).append(",\"buckets\":").append(buckets)
          .append(",\"seed\":\"").append(Long.toUnsignedString(seed)).append("\",\"updates\":").append(ups(u))
          .append(",\"total_weight\":").append(s.getTotalWeight_())
          .append(",\"queries\":").append(queries(s, q.subList(Math.max(0, q.size() - 600), q.size()))).append('}');
    }
    long[][] a = stream(1, 3000, 800), b = stream(2, 3000, 800);
    CountMinSketch sa = make(4, 128, 7), sb = make(4, 128, 7);
    for (long[] p : a) sa.update(p[0], p[1]);
    for (long[] p : b) sb.update(p[0], p[1]);
    sa.merge(sb);
    List<Long> q = new ArrayList<>();
    for (int i = 0; i < 200; i++) { q.add(a[i][0]); q.add(b[i][0]); }
    out.append("],\"merge\":{\"hashes\":4,\"buckets\":128,\"seed\":\"7\",\"a\":").append(ups(a))
        .append(",\"b\":").append(ups(b)).append(",\"total_weight\":").append(sa.getTotalWeight_())
        .append(",\"queries\":").append(queries(sa, q)).append("}}");
    System.out.println(out);
  }
}
