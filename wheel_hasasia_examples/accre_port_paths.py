# ================= ACCRE port: make the cronus root an environment variable (one scripted change) =================
#   python accre_port_paths.py            dry run: what would change, and what is left alone
#   python accre_port_paths.py apply      rewrite the files in place
# Every Python string literal that contains the cronus root
#     /home/mattm/projects/HSYMT
# becomes   (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "<rest>")
# so with HSYMT_ROOT unset nothing changes on cronus.  The edit is made token by token (tokenize), on the same line, so
# no line number moves (job49_common and others execute other files by line range).  Left alone and listed: comments,
# docstrings, bytes literals, and a literal that directly follows another string literal (implicit concatenation).
# Scope: tracked *.py under wheel_hasasia_examples, PAPER_figures, CW_transition, CW_lnL_check.  Not touched: notebooks,
# *.sh / *.sbatch launch records, logs, hpc_harbor, and any interpreter path (no script launches one; the interpreters
# are named in wheel_hasasia_examples/accre_env.sh).
import io, os, subprocess, sys, tokenize

LIT = "/home/mattm/projects/HSYMT"
EXPR = '__import__("os").environ.get("HSYMT_ROOT", "' + LIT + '")'
DIRS = ("wheel_hasasia_examples", "PAPER_figures", "CW_transition", "CW_lnL_check")
SELF = "wheel_hasasia_examples/accre_port_paths.py"
FS, FE = getattr(tokenize, "FSTRING_START", -1), getattr(tokenize, "FSTRING_END", -1)
SKIP = (tokenize.COMMENT, tokenize.NL, tokenize.NEWLINE, tokenize.INDENT, tokenize.DEDENT)


def spans(src):
    """(start, end, kind_of_previous_token, kind_of_next_token) for every string literal; f-strings as one span."""
    lines = src.splitlines(keepends=True); off = [0]
    for l in lines: off.append(off[-1]+len(l))
    pos = lambda rc: off[rc[0]-1]+rc[1]
    toks = list(tokenize.generate_tokens(io.StringIO(src).readline)); out = []; i = 0; sig = []          # sig: significant tokens
    while i < len(toks):
        t = toks[i]
        if t.type == tokenize.STRING: sig.append(("S", pos(t.start), pos(t.end)))
        elif t.type == FS:
            d = 1; j = i+1
            while d:
                d += (toks[j].type == FS)-(toks[j].type == FE); j += 1
            sig.append(("S", pos(t.start), pos(toks[j-1].end))); i = j-1
        elif t.type in (tokenize.NEWLINE,): sig.append(("NEWLINE", 0, 0))
        elif t.type in (tokenize.INDENT, tokenize.DEDENT, tokenize.NL, tokenize.COMMENT, tokenize.ENDMARKER): pass
        else: sig.append(("O", 0, 0))
        i += 1
    for k, (ty, a, b) in enumerate(sig):
        if ty == "S":
            out.append((a, b, sig[k-1][0] if k else "NEWLINE", sig[k+1][0] if k+1 < len(sig) else "NEWLINE"))
    return out


def rewrite(tok):
    """one string literal (source text) -> expression text, or None if it cannot be converted"""
    n = 0
    while tok[n] not in "'\"": n += 1
    pre = tok[:n]; q = tok[n:n+3] if tok[n:n+3] in ('"""', "'''") else tok[n]
    if "b" in pre.lower(): return None
    body = tok[n+len(q):len(tok)-len(q)]; parts = body.split(LIT); pieces = []
    for k, p in enumerate(parts):
        if k: pieces.append(EXPR)
        if p or (k == len(parts)-1 and k == 0): pieces.append(pre+q+p+q)
    return "("+" + ".join(pieces)+")"


def convert(src):
    done = 0; left = []; out = []; last = 0
    for a, b, prev, nxt in spans(src):
        tok = src[a:b]
        if LIT not in tok: continue
        line = src.count("\n", 0, a)+1
        if prev == "NEWLINE" and nxt == "NEWLINE": left.append((line, "docstring")); continue
        if prev == "S" or nxt == "S": left.append((line, "implicit concatenation")); continue
        new = rewrite(tok)
        if new is None: left.append((line, "bytes literal")); continue
        out.append(src[last:a]); out.append(new); last = b; done += 1
    out.append(src[last:]); return "".join(out), done, left


if __name__ == "__main__":
    apply = len(sys.argv) > 1 and sys.argv[1] == "apply"
    root = subprocess.check_output(["git", "rev-parse", "--show-toplevel"], cwd=os.path.dirname(os.path.abspath(__file__))).decode().strip()
    files = subprocess.check_output(["git", "ls-files", "--"]+[d+"/*.py" for d in DIRS], cwd=root).decode().split("\n")
    nf = nl = 0
    for f in sorted(x for x in files if x and x != SELF):
        p = os.path.join(root, f)
        with open(p, encoding="utf-8", newline="") as fh: src = fh.read()
        if LIT not in src: continue
        try: new, done, left = convert(src)
        except (tokenize.TokenError, SyntaxError, IndentationError) as e:
            print(f"SKIPPED (does not tokenize: {e}) {f}"); continue
        assert new.count("\n") == src.count("\n")
        if done:
            compile(new, f, "exec")                       # still valid Python
            nf += 1; nl += done
            if apply:
                with open(p, "w", encoding="utf-8", newline="") as fh: fh.write(new)
        rest = sum(LIT in l and "HSYMT_ROOT" not in l for l in new.splitlines())
        print(f"{'changed' if done else 'unchanged'} {f}: {done} literal(s)"+(f"; left: {left}" if left else "")+(f"; {rest} comment line(s) keep the path" if rest else ""))
    print(f"{'APPLIED' if apply else 'DRY RUN'}: {nl} literals in {nf} files")
