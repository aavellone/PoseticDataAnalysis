"""Validate the CRAN-mirroring public function API."""

import poseticDataAnalysis as pda


def diamond():
    return pda.POSet(["a", "b", "c", "d"],
                     [("a", "b"), ("a", "c"), ("b", "d"), ("c", "d")])


def test_free_query_functions():
    p = diamond()
    assert pda.POSetElements(p) == ["a", "b", "c", "d"]
    assert pda.POSetMinimals(p) == ["a"]
    assert pda.POSetMaximals(p) == ["d"]
    assert pda.Dominates(p, "d", "a") == [True]
    assert pda.IsDominatedBy(p, "a", "d") == [True]
    assert pda.IsComparableWith(p, "b", "c") == [False]
    assert pda.IsIncomparableWith(p, "b", "c") == [True]
    assert set(pda.UpsetOf(p, "a")) == {"a", "b", "c", "d"}
    assert set(pda.DownsetOf(p, "d")) == {"a", "b", "c", "d"}
    assert pda.IsUpset(p, ["d"]) is True
    assert pda.POSetMeet(p, ["b", "c"]) == "a"
    assert pda.POSetJoin(p, ["b", "c"]) == "d"
    assert pda.IsMaximal(p, "d") and pda.IsMinimal(p, "a")
    assert len(pda.DominanceMatrix(p)) == 4
    assert pda.OrderRelation(p)
    assert pda.CoverRelation(p)
    assert pda.IncomparabilityRelation(p) == [("b", "c")] or ("b", "c") in pda.IncomparabilityRelation(p)
    assert pda.ComparabilitySetOf(p, "a")
    assert "d" in pda.IncomparabilitySetOf(p, "b") or pda.IncomparabilitySetOf(p, "b") == ["c"]
    assert pda.IsExtensionOf(pda.LinearPOSet(["a", "b", "c", "d"]), p) is True
    print("free query functions OK")


def test_le_and_evaluation_drivers():
    p = diamond()
    # exact
    les = pda.LEGet(pda.LEGenerator(p))
    assert len(les) == 2
    # MCMC
    s = pda.LEGet(pda.LEBubleyDyer(p, seed="7"), n=50)
    assert len(s) == 50
    r = pda.BubleyDyerMRP(pda.BubleyDyerMRPGenerator(p, seed="7"), n=10000)
    assert r.n >= 10000
    e = pda.BubleyDyerEvaluation(
        pda.BuildBubleyDyerEvaluationGenerator(p, ["MutualRankingProbability"], seed="7"),
        n=10000)
    assert "MutualRankingProbability" in e.metrics
    print("LE / evaluation drivers OK")


def test_public_surface_matches_cran():
    # The non-CRAN functions must NOT be part of the public API.
    for name in ("FirstOrderDominanceAnalysis", "POSetFromCover", "POSetFromDominance"):
        assert not hasattr(pda, name), f"{name} should be hidden from the public API"
    # A representative sample of the CRAN functions must be present.
    for name in ("POSet", "OrderRelation", "Dominates", "ExactMRP", "BubleyDyerMRP",
                 "LEGet", "FuzzySeparationMinMax", "OptimalBidimensionalEmbedding",
                 "TransitiveClosure", "POSetMeet"):
        assert hasattr(pda, name), f"{name} must be public"
    print(f"public API surface OK ({len(pda.__all__)} names in __all__)")


def test_is_extension_of_element_order():
    # Regressione (AUDIT_2.0 A1): gli elementi vanno abbinati per nome, non per
    # ordine di inserimento.
    p = pda.POSet(["a", "b", "c"], [("a", "b")])
    q = pda.POSet(["c", "b", "a"], [("a", "b")])                # stesso poset
    ext = pda.POSet(["b", "a", "c"], [("a", "b"), ("a", "c")])  # estensione vera
    assert pda.IsExtensionOf(q, p) is True and pda.IsExtensionOf(p, q) is True
    assert pda.IsExtensionOf(ext, p) is True and pda.IsExtensionOf(p, ext) is False
    assert pda.IsExtensionOf(pda.POSet(["a", "b", "z"], []), p) is False
    # BinaryVariablePOSet contro un POSet generico (prima: eccezione)
    b = pda.BinaryVariablePOSet(["v1", "v2"])
    chain = pda.LinearPOSet(["00", "01", "10", "11"])
    assert pda.IsExtensionOf(chain, b) is True and pda.IsExtensionOf(b, chain) is False
    print("IsExtensionOf element order OK")


def test_lex_separation_single_variable():
    # Regressione (AUDIT_2.0 A2): con nvar=1 il risultato era NaN.
    m = 4
    s = pda.LexSeparation(1, m, types=["symmetric", "asymmetricLower"])
    for i in range(m):
        for j in range(m):
            assert s["symmetric"][i][j] == abs(i - j)
            assert s["asymmetricLower"][i][j] == max(j - i, 0)
    print("LexSeparation nvar=1 OK")


def _error_message(fn):
    try:
        fn()
    except Exception as e:  # noqa: BLE001 - si verifica solo il testo
        return str(e)
    raise AssertionError("expected an exception")


def test_error_messages_are_clean():
    # Regressione (AUDIT_2.0 C1): i messaggi C++ arrivano senza il prefisso
    # "file.cpp:riga:" e senza etichette interne, ma con tutto il testo
    # (anche quando contiene ':').
    p = pda.POSet(["a", "b", "c"], [("a", "b")])
    q = pda.POSet(["a", "z"], [])
    assert _error_message(lambda: pda.LinearSumPOSet([p, q])) == \
        "POSets are not disjoint! Overlapping element: a"
    assert _error_message(lambda: pda.UpsetOf(p, ["zz"])) == "EID not found for element 'zz'."
    assert _error_message(lambda: pda.POSet(["a", "a"], [])) == "element 'a' is duplicated."
    assert _error_message(lambda: pda.POSet(["x:1", "x:2"], [("x:2", "x:1"), ("x:1", "x:2")])) == \
        "The binary relation is not antisymmetric due to the comparability x:1 <= x:2"
    print("clean error messages OK")


if __name__ == "__main__":
    test_free_query_functions()
    test_le_and_evaluation_drivers()
    test_public_surface_matches_cran()
    test_is_extension_of_element_order()
    test_lex_separation_single_variable()
    test_error_messages_are_clean()
    print("ALL CRAN-API TESTS PASSED")
