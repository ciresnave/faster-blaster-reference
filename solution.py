def slaran_step(seed):
    s1, s2, s3, s4 = seed
    it4 = s4 * 2549
    it3_c = it4 // 4096
    it4 = it4 % 4096
    it3 = it3_c + s3 * 2549 + s4 * 2508
    it2_c = it3 // 4096
    it3 = it3 % 4096
    it2 = it2_c + s2 * 2549 + s3 * 2508 + s4 * 322
    it1_c = it2 // 4096
    it2 = it2 % 4096
    it1 = it1_c + s1 * 2549 + s2 * 2508 + s3 * 322 + s4 * 494
    it1 = it1 % 4096
    value = (it1 + (it2 + (it3 + it4 / 4096.0) / 4096.0) / 4096.0) / 4096.0
    return (it1, it2, it3, it4), value

seed = (1, 2, 3, 5)
for i in range(1, 9):
    seed, val = slaran_step(seed)
    print(f"Draw {i}: {val:.16f} | Seed: {seed}")
