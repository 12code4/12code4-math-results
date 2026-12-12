# Large certificate files deposited separately

These are the certificate vectors x and policy bits of the three largest upper bounds
(about 4.3 GB). They are not part of this record: they are available from the author and will be
deposited as a separate Zenodo record. They are not part of `saw-v2-archive.zip`. `z4k16_log.txt` is the producer's run log for Z^4 at k = 16 (the file
`log.txt` of our run, renamed).

| file | bytes | sha256 |
|---|---:|---|
| `z3k18.txt` | 1691 | `50ff718e3c17bb43454143c7be8c11016531b442ff117b18e4d6f07d5f071b64` |
| `z3k18_choice.bin.gz` | 128581954 | `ddb7b262c4edbde601983b0561c29c81fe80ed3caf9940cf2020d6b161d04662` |
| `z3k18_x.bin.gz.part00` | 419430400 | `7c7f3edeb4c5d3b872a65e9865d3c310e056b722d9716184504dceb1df36d116` |
| `z3k18_x.bin.gz.part01` | 419430400 | `34e52e62f9879b06937a76ea0323f066de69c8e0165506aec23bc2140687fa45` |
| `z3k18_x.bin.gz.part02` | 419430400 | `8cfdc3adc998230f73e48646bc660053e9a9f478d3254262462bcf654d950e71` |
| `z3k18_x.bin.gz.part03` | 99041338 | `9febed7c2aac4d67eab5f32f7a08840b068ea7adeafe692be3c2be351ba8b47f` |
| `trik18.txt` | 1596 | `05b4055053926c0a52182c3e63a288378395b3ccd5a6483910645cb8d14e75f1` |
| `trik18_choice.bin.gz` | 95480297 | `f5c2de79920695570a61e11ed666f1d45643ab44ae8e4bb525cce2b2d24c6ea2` |
| `trik18_x.bin.gz.part00` | 419430400 | `60983e8b89553d1a0f5698670fdd1f09c5c2c55684b394650dee2a0d92bce41f` |
| `trik18_x.bin.gz.part01` | 419430400 | `22305a5dd403933a0da16edd96c4469f4064b58c6949ab220a587651ef2fb29a` |
| `trik18_x.bin.gz.part02` | 419430400 | `0ec87c99d637b2d12ea42d8c18050c4d70db356d05324a6b8c57fc460d98e88e` |
| `trik18_x.bin.gz.part03` | 44485078 | `cd18862d1e754d2fb6136633a54ed5c84f6848645656b36e64a599059b34b674` |
| `z4k16_log.txt` | 1656 | `a725664a1d4765ee3300a752aa75ece99b4b0714b5539bf2c11b8ba7da9e0d4f` |
| `z4k16_choice.bin` | 223319490 | `97b3a3597d6f701bc48d86ab0f07953b04aff8d8de36cca8fe15b73905a7c793` |
| `z4k16_x.bin.part00` | 419430400 | `a0c092db1d039fcda7c7a099539a83db919d0edbd70823f64d4880d20b6ceda4` |
| `z4k16_x.bin.part01` | 419430400 | `a91161652197f452e7a4744683582279a3448676f8d9cb501890b0cd03db4e6f` |
| `z4k16_x.bin.part02` | 350725176 | `501aa516166638c39605c29385f99f9a0b727adfb1be50d383469b906eb97926` |

Joined and decompressed, the vectors have these hashes (they match the hashes the producing
runs recorded in `z3k18.txt`/`trik18.txt` and in the Z^4 log):

| file | sha256 |
|---|---|
| `z3k18_x.bin` = `cat z3k18_x.bin.gz.part0? \| gunzip` | `96edd87501027a8c683baf5a2bd0ba1c9ebcb3d6a83ac6d6b8d8c00746cfff4d` |
| `z3k18_choice.bin` = `gunzip z3k18_choice.bin.gz` | `59afb15ea008e39a084487a7a7e7902d78692d6e60ca79ad18549f50c3ccbba1` |
| `trik18_x.bin` = `cat trik18_x.bin.gz.part0? \| gunzip` | `e5e688a75ffe4b2ea7460b81c823920d17b424ffd1eb2b2a8d88d6d659877ecd` |
| `trik18_choice.bin` = `gunzip trik18_choice.bin.gz` | `1f714baeb62ac6e5aa3c4607daa487de1337bd8efbd626f5a5c3f79e86d6ceb9` |
| `z4k16_x.bin` = `cat z4k16_x.bin.part0?` | `840767fe0b3e2c260929e04524648413d60e2f4878ea6b62a58e78c1387a48c8` |
| `z4k16_choice.bin` (as deposited) | `97b3a3597d6f701bc48d86ab0f07953b04aff8d8de36cca8fe15b73905a7c793` |

Format: an x file is a uint64 count n followed by n uint64 entries, one per reachable state
in discovery order; a choice file is a uint64 count of transitions followed by 2 bits per
transition. Both are written by `src/indep_k18/auto_lean.c` (environment variables `XOUT` and
`CHOICEOUT`) and read by `src/verify_z4/stream_verify.c`.

The 4.6.12 certificate at k = 36 is not deposited: `coxeter_pt G2 36` regenerates it in
about 23 minutes; the hashes of the vector we checked are in `results/coxeter/verify_k36/`.
