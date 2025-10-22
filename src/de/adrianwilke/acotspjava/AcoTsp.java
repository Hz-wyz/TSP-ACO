package de.adrianwilke.acotspjava;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;

public class AcoTsp {

	// ---- 固定设置（仅按迭代上限停止） ----
	private static final int FIXED_MAX_ITERS = 5000; // 每个 try 的最大迭代次数
	private static final int FIXED_TRIES     = 10;   // 每个问题的独立运行次数

	// ---- 运行/汇总相关 ----
	public static long startTimeNs;
	public static boolean summaryMode = false;
	public static int optimumValue = 0; // 用于误差率

	// ---- 迭代级统计（跨所有 try 的所有迭代）----
	private static long totalIterations = 0L;
	private static double sumIterSeconds = 0.0;
	private static double sumBestLenSoFar = 0.0;   // 如需保留 best-so-far 的均值
	private static double sumErrPct = 0.0;         // 迭代误差率求和（用 iteration-best）
	private static long errCount = 0L;             // 参与误差平均的迭代计数（= 总迭代数）

	// ---- “每次查找(try)”用时统计 ----
	private static double sumTrySeconds = 0.0; // 所有 try 的总时间和
	private static int triesDone = 0;          // 完成的 try 数

	/* --------------------- 小工具 --------------------- */

	private static void ensureParentDirExists(String filePath) throws IOException {
		Path p = Path.of(filePath).toAbsolutePath();
		Path parent = p.getParent();
		if (parent != null && !Files.exists(parent)) {
			Files.createDirectories(parent);
		}
	}

	private static void writeTextFile(String filePath, String content) throws IOException {
		ensureParentDirExists(filePath);
		try (BufferedWriter out = Files.newBufferedWriter(Path.of(filePath), StandardCharsets.UTF_8)) {
			out.write(content);
		}
		System.out.println("[WRITE] " + Path.of(filePath).toAbsolutePath());
	}

	/** 从 TSPLIB 文件中读取 DIMENSION 值（兼容 "DIMENSION: 52" / "DIMENSION : 52" / "DIMENSION 52"） */
	private static int readDimensionFromTsplib(String path) {
		if (path == null) return -1;
		try (BufferedReader br = new BufferedReader(
				new InputStreamReader(new FileInputStream(path), StandardCharsets.UTF_8))) {
			String line;
			while ((line = br.readLine()) != null) {
				String s = line.trim();
				if (s.isEmpty()) continue;
				String upper = s.toUpperCase();
				if (upper.startsWith("DIMENSION")) {
					int idx = s.indexOf(':');
					if (idx >= 0) {
						String num = s.substring(idx + 1).trim();
						return Integer.parseInt(num);
					} else {
						String[] parts = s.split("\\s+");
						if (parts.length >= 2) {
							return Integer.parseInt(parts[1]);
						}
					}
				}
			}
		} catch (Exception e) {
			System.err.println("[WARN] readDimensionFromTsplib failed: " + e.getMessage());
		}
		return -1; // 未读到则返回 -1
	}

	/* --------------------- 算法流程（只按固定迭代数停止） --------------------- */

	// 不再使用 termination_condition()，完全按固定迭代数运行

	static void construct_solutions() {
		int k;
		int step;
		for (k = 0; k < Ants.n_ants; k++) {
			Ants.ant_empty_memory(Ants.ant[k]);
		}
		step = 0;
		for (k = 0; k < Ants.n_ants; k++)
			Ants.place_ant(Ants.ant[k], step);

		while (step < Tsp.n - 1) {
			step++;
			for (k = 0; k < Ants.n_ants; k++) {
				Ants.neighbour_choose_and_move_to_next(Ants.ant[k], step);
				if (Ants.acs_flag)
					Ants.local_acs_pheromone_update(Ants.ant[k], step);
			}
		}

		int finalStep = Tsp.n;
		for (k = 0; k < Ants.n_ants; k++) {
			Ants.ant[k].tour[Tsp.n] = Ants.ant[k].tour[0];
			Ants.ant[k].tour_length = Tsp.compute_tour_length(Ants.ant[k].tour);
			if (Ants.acs_flag)
				Ants.local_acs_pheromone_update(Ants.ant[k], finalStep);
		}
		InOut.n_tours += Ants.n_ants; // 仍可统计，但不再用于停止
	}

	static void init_try(int ntry) {
		Timer.start_timers();
		InOut.time_used = Timer.elapsed_time();
		InOut.time_passed = InOut.time_used;
		if (InOut.comp_report != null) {
			InOut.printToFile(InOut.comp_report, "Utilities.seed " + Utilities.seed);
		}
		InOut.n_tours = 1;
		InOut.iteration = 1;
		InOut.restart_iteration = 1;
		InOut.lambda = 0.05;
		Ants.best_so_far_ant.tour_length = Integer.MAX_VALUE;
		InOut.found_best = 0;

		if (!(Ants.acs_flag || Ants.mmas_flag || Ants.bwas_flag)) {
			Ants.trail_0 = 1. / ((Ants.rho) * Ants.nn_tour());
			Ants.init_pheromone_trails(Ants.trail_0);
		}
		if (Ants.bwas_flag) {
			Ants.trail_0 = 1. / ((double) Tsp.n * (double) Ants.nn_tour());
			Ants.init_pheromone_trails(Ants.trail_0);
		}
		if (Ants.mmas_flag) {
			Ants.trail_max = 1. / ((Ants.rho) * Ants.nn_tour());
			Ants.trail_min = Ants.trail_max / (2. * Tsp.n);
			Ants.init_pheromone_trails(Ants.trail_max);
		}
		if (Ants.acs_flag) {
			Ants.trail_0 = 1. / ((double) Tsp.n * (double) Ants.nn_tour());
			Ants.init_pheromone_trails(Ants.trail_0);
		}

		Ants.compute_total_information();

		if (InOut.comp_report != null)
			InOut.printToFile(InOut.comp_report, "begin try " + ntry);
		if (InOut.stat_report != null)
			InOut.printToFile(InOut.stat_report, "begin try " + ntry);
	}

	static void local_search() {
		for (int k = 0; k < Ants.n_ants; k++) {
			switch (LocalSearch.ls_flag) {
				case 1: LocalSearch.two_opt_first(Ants.ant[k].tour); break;
				case 2: LocalSearch.two_h_opt_first(Ants.ant[k].tour); break;
				case 3: LocalSearch.three_opt_first(Ants.ant[k].tour); break;
				default:
					System.err.println("type of local search procedure not correctly specified");
					System.exit(1);
			}
			Ants.ant[k].tour_length = Tsp.compute_tour_length(Ants.ant[k].tour);
			// 不再基于终止条件早停
		}
	}

	/**
	 * 统计并返回“本迭代最优（iteration-best）”的路径长度。
	 * 同时维持 best-so-far、report 等原逻辑。
	 */
	static int update_statistics_and_get_iterbest() {
		int iteration_best_ant = Ants.find_best();
		int iterBestLen = Ants.ant[iteration_best_ant].tour_length;

		if (iterBestLen < Ants.best_so_far_ant.tour_length) {
			InOut.time_used = Timer.elapsed_time();
			Ants.copy_from_to(Ants.ant[iteration_best_ant], Ants.best_so_far_ant);
			Ants.copy_from_to(Ants.ant[iteration_best_ant], Ants.restart_best_ant);
			InOut.found_best = InOut.iteration;
			InOut.restart_found_best = InOut.iteration;
			InOut.found_branching = InOut.node_branching(InOut.lambda);
			InOut.branching_factor = InOut.found_branching;
			InOut.write_report();
		}
		if (iterBestLen < Ants.restart_best_ant.tour_length) {
			Ants.copy_from_to(Ants.ant[iteration_best_ant], Ants.restart_best_ant);
			InOut.restart_found_best = InOut.iteration;
		}
		return iterBestLen;
	}

	static void search_control_and_statistics() {
		if ((InOut.iteration % 100) == 0 && !summaryMode) {
			InOut.population_statistics();
			InOut.branching_factor = InOut.node_branching(InOut.lambda);
			System.out.println(
					"best so far " + Ants.best_so_far_ant.tour_length +
							", iteration: " + InOut.iteration +
							", time " + Timer.elapsed_time() +
							", b_fac " + InOut.branching_factor
			);
		}
	}

	static void as_update() { for (int k = 0; k < Ants.n_ants; k++) Ants.global_update_pheromone(Ants.ant[k]); }
	static void eas_update() { for (int k = 0; k < Ants.n_ants; k++) Ants.global_update_pheromone(Ants.ant[k]); Ants.global_update_pheromone_weighted(Ants.best_so_far_ant, Ants.elitist_ants); }
	static void ras_update() { /* unchanged */ }
	static void mmas_update() { /* unchanged */ }
	static void bwas_update() { /* unchanged */ }
	static void acs_global_update() { Ants.global_acs_pheromone_update(Ants.best_so_far_ant); }

	static void pheromone_trail_update() {
		if (Ants.as_flag || Ants.eas_flag || Ants.ras_flag || Ants.bwas_flag || Ants.mmas_flag) {
			if (LocalSearch.ls_flag != 0) {
				if (Ants.mmas_flag) Ants.mmas_evaporation_nn_list();
				else Ants.evaporation_nn_list();
			} else {
				Ants.evaporation();
			}
		}
		if (Ants.as_flag) as_update();
		else if (Ants.eas_flag) eas_update();
		else if (Ants.ras_flag) ras_update();
		else if (Ants.mmas_flag) mmas_update();
		else if (Ants.bwas_flag) bwas_update();
		else if (Ants.acs_flag) acs_global_update();

		if (Ants.mmas_flag && LocalSearch.ls_flag == 0)
			Ants.check_pheromone_trail_limits();

		if (Ants.as_flag || Ants.eas_flag || Ants.ras_flag || Ants.mmas_flag || Ants.bwas_flag) {
			if (LocalSearch.ls_flag != 0)
				Ants.compute_nn_list_total_information();
			else
				Ants.compute_total_information();
		}
	}

	public static void main(String[] args) {
		// 0) 解析参数，拿到 --tsplibfile；并把 --summary / --optimum 抽出，其余暂存到 forward
		String tspPath = null;
		java.util.List<String> forward = new java.util.ArrayList<>();

		for (int i = 0; i < args.length; i++) {
			String a = args[i];
			if ("--summary".equalsIgnoreCase(a)) { summaryMode = true; continue; }
			if (("--optimum".equalsIgnoreCase(a) || "-o".equals(a)) && i + 1 < args.length) {
				try { optimumValue = Integer.parseInt(args[i + 1]); } catch (Exception ignored) {}
				forward.add(a); forward.add(args[++i]); continue;
			}
			if (("--tsplibfile".equalsIgnoreCase(a) || "-i".equals(a)) && i + 1 < args.length) {
				tspPath = args[i + 1];
				forward.add(a); forward.add(args[++i]);
				continue;
			}
			forward.add(a);
		}

		// 0.1) 如果没显式传 --ants，则依据 DIMENSION 自动注入
		boolean hasAnts = false;
		for (int i = 0; i < forward.size(); i++) {
			String s = forward.get(i);
			if ("--ants".equalsIgnoreCase(s) || "-m".equalsIgnoreCase(s)) { hasAnts = true; break; }
		}
		if (!hasAnts && tspPath != null) {
			int n = readDimensionFromTsplib(tspPath);
			if (n > 0) {
				int mAuto = 64 * (int)Math.ceil(Math.sqrt(n) / 16.0);
				if (mAuto < 1) mAuto = 1;
				System.out.println("[INFO] autoset --ants from DIMENSION: n=" + n + " -> m=" + mAuto);
				forward.add("--ants"); forward.add(Integer.toString(mAuto));
			} else {
				System.out.println("[WARN] DIMENSION 未读取到，保留默认 --ants（或请手动指定）。");
			}
		}

		String[] coreArgs = forward.toArray(new String[0]);

		// 开始计时
		startTimeNs = System.nanoTime();

		// 初始化
		Timer.start_timers();
		InOut.init_program(coreArgs);

		if (optimumValue <= 0 && InOut.optimal > 0) {
			optimumValue = InOut.optimal;
		}

		// 固定 tries=10
		InOut.max_tries = FIXED_TRIES;

		Tsp.instance.nn_list = Tsp.compute_nn_lists();
		Ants.pheromone = Utilities.generate_double_matrix(Tsp.n, Tsp.n);
		Ants.total     = Utilities.generate_double_matrix(Tsp.n, Tsp.n);

		InOut.time_used = Timer.elapsed_time();
		if (!summaryMode) {
			System.out.println("Initialization took " + InOut.time_used + " seconds\n");
		}

		// 主循环：仅按迭代次数停止（每个 try 跑满 FIXED_MAX_ITERS）
		for (InOut.n_try = 0; InOut.n_try < InOut.max_tries; InOut.n_try++) {

			init_try(InOut.n_try);

			for (; InOut.iteration <= FIXED_MAX_ITERS; InOut.iteration++) {
				double t0 = Timer.elapsed_time();

				construct_solutions();
				if (LocalSearch.ls_flag > 0) local_search();

				// 获取“本迭代最优长度”
				int iterBestLen = update_statistics_and_get_iterbest();

				pheromone_trail_update();
				search_control_and_statistics();

				double t1 = Timer.elapsed_time();
				double delta = Math.max(0.0, t1 - t0);
				sumIterSeconds += delta;
				totalIterations += 1;

				// —— 统计 best-so-far 的平均值（可选保留）
				sumBestLenSoFar += Ants.best_so_far_ant.tour_length;

				// —— 累计“按迭代定义的误差率”：iteration-best 与给定最优比较
				if (optimumValue > 0) {
					double errPct = 100.0 * (iterBestLen - optimumValue) / (double) optimumValue;
					sumErrPct += errPct;
					errCount += 1; // 与 totalIterations 等同
				}
			}

			// —— 累计本次 try 的总用时（本 try 从 init_try() 到此的时长）——
			double thisTrySec = Timer.elapsed_time();
			sumTrySeconds += thisTrySec;
			triesDone++;

			InOut.exit_try(InOut.n_try);
		}

		InOut.exit_program();

		double avgTimePerIter = (totalIterations > 0) ? (sumIterSeconds / totalIterations) : Double.NaN;
		double avgLenSoFarPerIter  = (totalIterations > 0) ? (sumBestLenSoFar / totalIterations)  : Double.NaN;
		double avgErrPct      = (errCount > 0)       ? (sumErrPct / errCount)          : Double.NaN; // 按迭代平均
		double avgTimePerTry  = (triesDone > 0)      ? (sumTrySeconds / triesDone)     : Double.NaN;

		if (summaryMode) {
			StringBuilder sb = new StringBuilder();
			sb.append(String.format(java.util.Locale.US, "平均时间（秒/次查找）: %.6f%n", avgTimePerTry));
			sb.append(String.format(java.util.Locale.US, "平均时间（秒/迭代）: %.6f%n", avgTimePerIter));
			sb.append(String.format(java.util.Locale.US, "平均best-so-far（按迭代）: %.4f%n",  avgLenSoFarPerIter));
			if (optimumValue > 0) {
				sb.append(String.format(java.util.Locale.US, "平均错误率（按迭代）: %.4f%%%n", avgErrPct));
			} else {
				sb.append("平均错误率（按迭代）: N/A (未提供最优解)\n");
			}

			String outFile = "E:/AS/" + Tsp.instance.name + ".txt";
			try {
				writeTextFile(outFile, sb.toString());
			} catch (IOException e) {
				System.err.println("Write summary failed: " + outFile + " (" + e.getMessage() + ")");
				System.exit(1);
			}

			System.out.print(sb.toString());

		} else {
			System.out.printf(java.util.Locale.US, "平均时间（秒/次查找）: %.6f%n", avgTimePerTry);
			System.out.printf(java.util.Locale.US, "平均时间（秒/迭代）: %.6f%n", avgTimePerIter);
			System.out.printf(java.util.Locale.US, "平均best-so-far（按迭代）: %.4f%n",  avgLenSoFarPerIter);
			if (optimumValue > 0) {
				System.out.printf(java.util.Locale.US, "平均错误率（按迭代）: %.4f%%%n", avgErrPct);
			} else {
				System.out.println("平均错误率（按迭代）: N/A (未提供最优解)");
			}
		}
	}
}
