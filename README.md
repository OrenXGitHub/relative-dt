# Relative Donaldson–Thomas Theory and Formal Gluing

Oren Ben-Bassat and Tony Pantev

Unpublished draft.

## [Read the current manuscript (PDF)](relative-dt.pdf)

To follow the script links, [download the PDF](https://github.com/OrenXGitHub/relative-dt/raw/refs/heads/main/relative-dt.pdf) and open it in a PDF viewer.

We study Donaldson–Thomas invariants of Calabi–Yau threefolds by cutting a threefold into the formal completion along a smooth subvariety and its open complement, which meet in the punctured formal neighborhood of Ben-Bassat and Temkin. We construct a residue trace on that boundary and its two filling nullhomotopies, and prove that the virtual class of the glued moduli space is the refined intersection of the two relative classes. The main example is a tangent sewing: for quartic sections of a rank-five quadric in P^5 degenerating to two Fano threefolds glued along a K3 surface, the two genus-two restriction curves are tangent, and a nearby smooth quartic section carries a single stable bundle whose moduli space is a double point with potential s^3, Behrend weight 2 and twisted monodromy of order six. A genus-nine double cover has three boundary contributions whose total virtual degree is 2016. Formal cuts recover Thomas's count 96 on a K3 surface times an elliptic curve and a count 9 on a (2,3,2) hypersurface.

## arXiv

The arXiv link will be added here after submission.

## Computations

[verify_examples.py](calculations/verify_examples.py) checks the intersection numbers, indices and monodromy matrices used in the examples. The [calculation guide](calculations/README.md) lists each check with its location in the paper. Run all checks from the repository root:

```bash
python3 calculations/verify_examples.py
```

## Requirements

- Python 3.8 or newer (standard library only)
