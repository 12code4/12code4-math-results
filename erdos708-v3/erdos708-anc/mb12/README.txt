Programs and outputs for Part III (h(A,I) <= 2n at every M). Exact integer or rational arithmetic throughout.
  scalar_a2.py        finite check of inequality (6) of Part III, in the proof of the scalar comparison lemma, 9 <= N <= NMAX
                      outputs: scalar_a2_out.txt (NMAX = 2*10^6), scalar_a2_out_1e7.txt (NMAX = 10^7)
  row_certificate.py  the row inequality for 100 <= M <= 2400: criteria (F1), (F2), else exact linear programmes
                      with dual certificates verified in exact rational arithmetic
                      outputs: row_certificate_100_2400.txt; row_certificate_sample_above_2400.txt (a check of the
                      hand proof at M = 2401, 2500, 2809, 4096, 5041)
  small_m_sdr.py      the criterion N_M(y) <= floor(M/y) of the lemma for M <= 194, run for 2 <= M <= 400
                      output: small_m_sdr_out.txt
  gap_test.py         random exact tests of the window comparison lemma (not part of the proof)
                      output: gap_test_out.txt
Run with python3 (3.10 or later); see the usage line at the top of each program.
