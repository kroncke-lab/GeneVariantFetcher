"""Version 3 evidence for a variant's target phenotype and linked individuals."""

from typing import Annotated, Literal

from pydantic import BaseModel, ConfigDict, Field, StringConstraints, model_validator


Text = Annotated[str, StringConstraints(strip_whitespace=True, min_length=1)]
Count = Annotated[int, Field(ge=0)]


class EvidenceRecord(BaseModel):
    model_config = ConfigDict(extra="forbid", strict=True)


class ReportedPartition(EvidenceRecord):
    positive: Count | None
    negative: Count | None
    quote: Text
    locator: Text

    @model_validator(mode="after")
    def has_numeric_evidence(self):
        if self.positive is None and self.negative is None:
            raise ValueError("A reported partition needs at least one printed count")
        return self


class Finding(EvidenceRecord):
    phenotype: Text
    quote: Text
    locator: Text
    timing: Text | None
    role: Literal["adjacent", "target", "other"]


class Person(EvidenceRecord):
    person_label: Text
    linkage_quote: Text
    target_status: Literal["positive", "negative", "unknown"]
    status_quote: str
    locator: Text
    findings: list[Finding]

    @model_validator(mode="after")
    def has_status_evidence(self):
        if self.target_status != "unknown" and not self.status_quote.strip():
            raise ValueError(
                "A positive or negative target status needs a source quote"
            )
        return self


class PhenotypeContext(EvidenceRecord):
    target_disease: Text
    reported_partition: ReportedPartition | None
    people: list[Person]

    @model_validator(mode="after")
    def has_distinct_evidence(self):
        if not self.people and self.reported_partition is None:
            raise ValueError("Use null for a phenotype_context without evidence")
        labels = [" ".join(p.person_label.casefold().split()) for p in self.people]
        if len(labels) != len(set(labels)):
            raise ValueError("Merge findings for each person into a single entry")
        return self
