using System;

public class LapackRand {
    public static double Laran(ref int[] iseed) {
        // M1 = 494, M2 = 322, M3 = 2508, M4 = 2549
        long m1 = 494, m2 = 322, m3 = 2508, m4 = 2549;
        long it;
        
        it = (long)iseed[0] * m4 + (long)iseed[1] * m3 + (long)iseed[2] * m2 + (long)iseed[3] * m1;
        iseed[0] = (int)(it % 4096);
        
        it = it / 4096 + (long)iseed[1] * m4 + (long)iseed[2] * m3 + (long)iseed[3] * m2;
        iseed[1] = (int)(it % 4096);
        
        it = it / 4096 + (long)iseed[2] * m4 + (long)iseed[3] * m3;
        iseed[2] = (int)(it % 4096);
        
        it = it / 4096 + (long)iseed[3] * m4;
        iseed[3] = (int)(it % 4096);
        
        double res = (double)iseed[0] / 4096.0;
        res = (res + (double)iseed[1]) / 4096.0;
        res = (res + (double)iseed[2]) / 4096.0;
        res = (res + (double)iseed[3]) / 4096.0;
        return res;
    }

    public static void Main() {
        int[] seed = { 1, 2, 3, 5 };
        
        int[] seed1 = (int[])seed.Clone();
        double t1 = Laran(ref seed1);
        Console.WriteLine($"1) t1: {t1:F15}");
        Console.WriteLine($"   Seed: [{seed1[0]}, {seed1[1]}, {seed1[2]}, {seed1[3]}]");
        
        double t_dist2 = 2.0 * t1 - 1.0;
        Console.WriteLine($"2) IDIST=2: {t_dist2:F15}");
        
        int[] seed2 = (int[])seed.Clone();
        double r1 = Laran(ref seed2);
        double r2 = Laran(ref seed2);
        double dist3 = Math.Sqrt(-2.0 * Math.Log(r1)) * Math.Cos(2.0 * Math.PI * r2);
        Console.WriteLine($"3) r1: {r1:F15}, r2: {r2:F15}");
        Console.WriteLine($"   IDIST=3: {dist3:F15}");
        Console.WriteLine($"   Final Seed: [{seed2[0]}, {seed2[1]}, {seed2[2]}, {seed2[3]}]");
    }
}
