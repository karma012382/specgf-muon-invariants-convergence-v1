# 행렬 분해에서 스펙트럼 경사 흐름의 다항 불변량과 수렴

Kangsu Kim | ORCID 0009-0003-3133-8151 | KΛRMA Research | KARMA082@proton.me

행렬 Y를 AB로 분해할 때 각 인자의 기울기에서 특이값 s를 s/√(s²+β)로 바꾸어 따라가는 흐름을 다룬다. β > 0을 고정하면 어떤 초기값에서 시작해도 두 인자가 유계이고 한 임계점으로 수렴하며, 거의 모든 초기값에서 그 극한은 전역 최소다. Kang 등(arXiv:2602.06385v2, 7쪽)이 일반 초기값에서 풀리지 않았다고 적은 유계성 물음의 답이다. 같은 쪽의 추측, 곧 다항 불변량이 상수뿐이라는 것도 증명했다.

고정된 m×n 목표 행렬 Y를 두 행렬 A와 B의 곱으로 근사한다. A의 열 수이자 B의 행 수인 r을 폭이라 한다. 이 글은 각 인자의 기울기에 따로 스펙트럼 변환을 적용하는 연속시간 흐름을 다룬다.

## 무엇이 보존되는가

정리 1의 조건에서 폭 r이 m+n보다 작으면 다항 불변량은 상수뿐이다. r이 m+n 이상이면 A 아래에 B의 전치를 쌓은 행렬에서 열 m+n개를 골라 만든 행렬식들이 모든 다항 불변량을 생성한다. 콤팩트 극분해를 쓰는 경우 두 기울기의 랭크가 모두 min(m,n,r)인 영역에서 보존 조건을 검사한다.

## 어디로 수렴하는가

평활화 매개변수 β를 양수로 고정하면 모든 폭과 모든 초기값에서 두 인자는 유계이고 하나의 임계점으로 수렴한다. 르베그 측도에 관해 거의 모든 초기값에서 그 극한은 전역최소점이다.

## 선행 연구와 검증 범위

Li–Zeng [3]은 m=1, β>0에서 폭의 문턱 r=n+1을 밝혔고 상대 배율로 두 기울기를 분리했다. Rhee et al. [4]은 정렬 후의 보존량을 제시했다. 이들의 스칼라 목표와 양의 잔차 조건에서 각운동량의 제곱은 2차 소행렬식의 제곱합이다. 원고 §6에서 두 결과와의 관계를 설명한다.

정리의 근거는 수기 증명이다. verify.py는 §7의 유한한 사례를 정수와 유리수로 검산한다. Lean 형식 증명은 포함하지 않는다. 이산 Muon과 콤팩트 극분해의 랭크가 바뀌는 지점을 지나는 전역 해의 연장은 범위 밖이다.

Large language models (Claude Opus, Gemini, and GPT/Codex) were used in proof search, exact-integer verification, and drafting. I directed the research, set the verification standards, reviewed all results, and take full responsibility for the content.
