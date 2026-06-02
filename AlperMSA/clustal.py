import numpy as np
import time
import requests

class AlperMSA:
    def __init__(self, seqs):
        self.seqs = seqs
        self.n = len(seqs)

    def calc_matrix(self):
        km = lambda s: {s[i:i+2] for i in range(len(s)-1)}
        d = lambda s1, s2: 1.0 - len(km(s1) & km(s2)) / (len(km(s1) | km(s2)) or 1)
        self.M = np.array([[d(s1, s2) for s2 in self.seqs] for s1 in self.seqs])
        return self.M

    def build_tree(self):
        clusters, tree, sizes = {i: [i] for i in range(self.n)}, {i: i for i in range(self.n)}, {i: 1 for i in range(self.n)}
        dists = {(i, j): self.M[i][j] for i in range(self.n) for j in range(i+1, self.n)}
        nxt = self.n

        while len(clusters) > 1:
            (c1, c2), _ = min(dists.items(), key=lambda x: x[1])
            tree[nxt] = (tree[c1], tree[c2])

            for c in clusters:
                if c in (c1, c2): continue
                k1, k2 = tuple(sorted((c1, c))), tuple(sorted((c2, c)))
                dists[tuple(sorted((nxt, c)))] = (dists[k1]*sizes[c1] + dists[k2]*sizes[c2]) / (sizes[c1]+sizes[c2])

            for c in (c1, c2):
                del clusters[c]
                dists = {k: v for k, v in dists.items() if c not in k}

            clusters[nxt], sizes[nxt], nxt = [nxt], sizes[c1] + sizes[c2], nxt + 1

        self.root = tree[list(clusters.keys())[0]]
        return self.root

    def align(self, p1, p2):
        l1, l2 = len(p1[0]), len(p2[0])
        dp = np.zeros((l1 + 1, l2 + 1))
        for i in range(1, l1 + 1): dp[i][0] = -i
        for j in range(1, l2 + 1): dp[0][j] = -j

        m_score = lambda c1, c2: sum(0 if x=='-' and y=='-' else (1 if x==y else -1) for x in c1 for y in c2) / (len(p1)*len(p2))

        for i in range(1, l1 + 1):
            for j in range(1, l2 + 1):
                dp[i][j] = max(dp[i-1][j-1] + m_score([s[i-1] for s in p1], [s[j-1] for s in p2]), dp[i-1][j] - 1, dp[i][j-1] - 1)

        i, j, a1, a2 = l1, l2, ["" for _ in p1], ["" for _ in p2]
        while i > 0 or j > 0:
            if i > 0 and j > 0 and np.isclose(dp[i][j], dp[i-1][j-1] + m_score([s[i-1] for s in p1], [s[j-1] for s in p2])):
                a1, a2, i, j = [p[i-1]+a for p, a in zip(p1, a1)], [p[j-1]+a for p, a in zip(p2, a2)], i-1, j-1
            elif i > 0 and np.isclose(dp[i][j], dp[i-1][j] - 1):
                a1, a2, i = [p[i-1]+a for p, a in zip(p1, a1)], ["-"+a for a in a2], i-1
            else:
                a1, a2, j = ["-"+a for a in a1], [p[j-1]+a for p, a in zip(p2, a2)], j-1
        return a1 + a2

    def run(self):
        parse = lambda node: [self.seqs[node]] if isinstance(node, int) else self.align(parse(node[0]), parse(node[1]))
        return self.calc_matrix(), self.build_tree(), parse(self.root)


def run_clustal_omega_api(sequences, email="alper@example.com"):
    fasta_data = "".join(f">seq_{i+1}\n{seq}\n" for i, seq in enumerate(sequences))
    submit_url = "https://www.ebi.ac.uk/Tools/services/rest/clustalo/run"
    payload = {'email': email, 'stype': 'dna', 'sequence': fasta_data}
    
    try:
        response = requests.post(submit_url, data=payload, headers={'Content-Type': 'application/x-www-form-urlencoded'})
        if response.status_code != 200:
            return None
        job_id = response.text.strip()
    except Exception:
        return None

    status_url = f"https://www.ebi.ac.uk/Tools/services/rest/clustalo/status/{job_id}"
    attempts = 0
    while attempts < 15:
        try:
            status = requests.get(status_url).text.strip()
            if status == "FINISHED":
                break
            elif status in ["ERROR", "FAILURE"]:
                return None
            time.sleep(1.5)
            attempts += 1
        except Exception:
            return None
    else:
        return None

    result_url = f"https://www.ebi.ac.uk/Tools/services/rest/clustalo/result/{job_id}/aln-clustal_num"
    try:
        res = requests.get(result_url)
        return res.text if res.status_code == 200 else None
    except Exception:
        return None


if __name__ == "__main__":
    diziler = ["ATGC", "ATCC", "AGCC"]
    print("Girdiler:", ", ".join(diziler))

    # Yerel Hizalama Sonucu
    try:
        sonuc = AlperMSA(diziler).run()[2]
        print("\nYerel Hizalama:")
        for s in sonuc:
            print(s)
    except Exception as e:
        print("\nYerel Hizalama Hatası:", e)

    # Clustal Omega API Hizalama Sonucu
    api_sonuc = run_clustal_omega_api(diziler)
    if api_sonuc:
        print("\nClustal Omega:")
        for line in api_sonuc.strip().split("\n"):
            parts = line.split()
            if len(parts) >= 2 and parts[0].startswith("seq_"):
                print(f"{parts[0]}: {parts[1]}")
    else:
        print("\nClustal Omega API Hatası.")
