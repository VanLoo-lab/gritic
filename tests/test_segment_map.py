"""Input-position keys and exact territory used in replay."""
import pandas as pd
import pytest

from gritic.dataloader import prepare_sample_inputs


@pytest.mark.parametrize("supplied", [True, False])
def test_segment_map_preserves_islands_and_gaps(supplied):
    cn = pd.DataFrame(dict(
        Chromosome=["X"] * 4, Segment_ID=["right", "left", "zero", "weak"],
        Segment_Start=[50, 0, 10, 30], Segment_End=[60, 10, 20, 40],
        Major_CN=[2, 2, 0, 2], Minor_CN=[0] * 4,
    ), index=[1, 1, 7, 9])
    snvs = pd.DataFrame(dict(
        Chromosome=["chrX"] * 8, Position=[0, 9, 10, 20, 30, 45, 50, 59],
        Tumor_Alt_Count=[4, 4, 4, 4, 4, 1, 4, 4], Tumor_Ref_Count=[6] * 8,
    ))
    if supplied:
        snvs["Segment_ID"] = ["left", "left", "zero", "other", "weak", "other", "right", "right"]
    with pytest.warns(UserWarning):
        prepared = prepare_sample_inputs(cn, snvs, sex="XY", drop_unmatched_snvs=True, min_mutation_count=2)
    mapping = prepared.segment_map
    assert mapping.mode == ("supplied" if supplied else "coordinate")
    spans = mapping.intervals
    assert spans.Source_Row.tolist() == [0, 1, 2, 3]
    assert spans.Source_Segment_ID.tolist() == cn.Segment_ID.tolist()
    assert spans.Normal_Total_CN.tolist() == [1] * 4
    assert spans.Support.fillna(-1).tolist() == [2, 2, -1, 1]
    assert spans.Reason.fillna("").tolist() == ["", "", "zero-copy", "insufficient-support"]
    assert spans.Segment_ID.dropna().tolist() == ["X-0-60"] * 2
    assert spans.Final_Start.dropna().tolist() == [0, 0]
    assert spans.Final_End.dropna().tolist() == [60, 60]
    rows = mapping.observations
    assert rows.Mutation_Row.tolist() == list(range(8))
    assert rows.Source_Row.fillna(-1).tolist() == [1, 1, 2, -1, 3, -1, 0, 0]
    assert rows.GRITIC_Mutation_ID.dropna().tolist() == prepared.mutation_table.GRITIC_Mutation_ID.tolist()
    assert rows.Reason.iloc[2] == "zero-copy"
    assert rows.Reason.iloc[4] == "insufficient-support"
    assert rows.Read_Passed.iloc[4]
    assert pd.isna(rows.Read_Passed.iloc[2])
    if supplied:
        assert mapping.gaps.empty
        assert rows.Reason.iloc[3] == "unmatched-segment"
    else:
        assert list(mapping.gaps.itertuples(index=False, name=None)) == [
            ("X", 20, 30, "X-0-60"), ("X", 40, 50, "X-0-60")]
        assert rows.Segment_ID.iloc[3] == "X-0-60"
        assert rows.Reason.iloc[5] == "read-filters"
        assert not rows.Read_Passed.iloc[5]


def test_exact_coordinates_and_input_row_keys_across_drops():
    offset = 2**53 + 1
    cn = pd.DataFrame(dict(
        Chromosome=["Y", "chr1", "chr1"],
        Segment_Start=[0, offset, offset+6], Segment_End=[10, offset+3, offset+10],
        Major_CN=[1, 2, 2], Minor_CN=[0, 1, 1],
    ))
    calls = pd.DataFrame(dict(
        Chromosome=["Y", "1", "1", "1", "1"],
        Position=[0, offset, offset+3, offset+6, offset+10],
        Tumor_Alt_Count=[3] * 5, Tumor_Ref_Count=[7] * 5,
    ))
    with pytest.warns(UserWarning):
        result = prepare_sample_inputs(cn, calls, sex="XX", min_mutation_count=1,
                                       drop_unmatched_chromosomes=True, drop_unmatched_snvs=True)
    mapping = result.segment_map
    assert mapping.intervals.Reason.iloc[0] == "unmatched-chromosome"
    assert mapping.intervals.Normal_Total_CN.dtype == "Int64"
    assert pd.isna(mapping.intervals.Normal_Total_CN.iloc[0])
    assert mapping.intervals.Normal_Total_CN.iloc[1] == 2
    assert mapping.intervals.Final_Start.iloc[1] == offset
    assert mapping.intervals.Final_End.iloc[2] == offset+10
    assert mapping.gaps.Segment_Start.tolist() == [offset+3]
    assert mapping.gaps.Segment_End.tolist() == [offset+6]
    assert mapping.observations.Source_Row.fillna(-1).tolist() == [-1, 1, -1, 2, -1]
    assert mapping.observations.Reason.dropna().tolist() == ["unmatched-chromosome", "unmatched-segment"]
    assert result.mutation_table.Position.tolist() == [offset, offset+3, offset+6]
