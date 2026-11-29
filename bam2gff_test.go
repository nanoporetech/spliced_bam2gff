package main

import (
	"testing"

	"github.com/biogo/biogo/io/featio/gff"
	"github.com/biogo/hts/sam"
)

// Build a mapped record with the CIGAR 50M12D20M100N30M at position 100 (0-based).
func newDeletionRecord(t *testing.T) *sam.Record {
	ref, err := sam.NewReference("chr1", "", "", 2000, nil, nil)
	if err != nil {
		t.Fatal(err)
	}
	if _, err = sam.NewHeader(nil, []*sam.Reference{ref}); err != nil {
		t.Fatal(err)
	}
	cigar := []sam.CigarOp{
		sam.NewCigarOp(sam.CigarMatch, 50),
		sam.NewCigarOp(sam.CigarDeletion, 12),
		sam.NewCigarOp(sam.CigarMatch, 20),
		sam.NewCigarOp(sam.CigarSkipped, 100),
		sam.NewCigarOp(sam.CigarMatch, 30),
	}
	return &sam.Record{Name: "r_del12", Ref: ref, Pos: 100, MatePos: -1, MapQ: 60, Cigar: cigar}
}

// Count the exon features produced for a record.
func countExons(feats []gff.Feature) int {
	n := 0
	for _, f := range feats {
		if f.Feature == "exon" {
			n++
		}
	}
	return n
}

// Deletions only become introns when they are larger than the -d threshold.
func TestDeletionThreshold(t *testing.T) {
	cases := []struct {
		maxDel int
		exons  int
	}{
		{-1, 2}, // Default: only N operations split exons.
		{12, 2}, // A 12 nt deletion is not larger than 12.
		{10, 3}, // A 12 nt deletion is larger than 10.
	}
	for _, c := range cases {
		feats := SplicedSAM2GFF(newDeletionRecord(t), true, StrandRead, c.maxDel)
		if got := countExons(feats); got != c.exons {
			t.Errorf("maxDel=%d: got %d exons, want %d", c.maxDel, got, c.exons)
		}
	}
}
