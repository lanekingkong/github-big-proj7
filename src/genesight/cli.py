"""
GeneSight CLI — Command-line interface for genomic analysis.
"""

import click
from rich.console import Console
from rich.table import Table
from rich.progress import Progress

console = Console()


@click.group()
@click.version_option(version="1.0.0", prog_name="GeneSight AI")
def cli():
    """GeneSight AI: Genomic Intelligence & Variant Analysis Platform."""
    pass


@cli.command()
@click.argument("vcf_file", type=click.Path(exists=True))
@click.option("--output", "-o", default="annotated_variants.tsv", help="Output file path.")
@click.option("--genome", default="hg38", help="Reference genome: hg19 or hg38.")
def annotate(vcf_file: str, output: str, genome: str):
    """Annotate variants from a VCF file with population frequency, clinical significance,
    and functional impact predictions."""
    from genesight.core.annotator import VariantAnnotator
    from genesight.core.loader import VCFLoader

    console.print(f"[bold]Loading VCF:[/bold] {vcf_file}")
    loader = VCFLoader(vcf_file, genome=genome)
    variants = loader.load()

    console.print(f"  Variants loaded: {len(variants)}")

    annotator = VariantAnnotator(genome=genome)
    with Progress() as progress:
        task = progress.add_task("[cyan]Annotating variants...", total=len(variants))
        annotated = annotator.annotate_batch(variants, progress_callback=lambda: progress.advance(task))

    # Export
    import pandas as pd
    df = pd.DataFrame([v.to_dict() for v in annotated])
    df.to_csv(output, sep="\t", index=False)
    console.print(f"[bold green]Annotated {len(annotated)} variants → {output}[/bold green]")


@cli.command()
@click.argument("vcf_file", type=click.Path(exists=True))
@click.option("--output", "-o", default="pathogenicity_report.tsv", help="Output file path.")
@click.option("--threshold", default=0.5, help="Pathogenicity score threshold (0-1).")
def predict(vcf_file: str, output: str, threshold: float):
    """Predict pathogenicity scores for variants using ensemble models."""
    from genesight.core.predictor import PathogenicityPredictor
    from genesight.core.loader import VCFLoader

    console.print(f"[bold]Loading VCF:[/bold] {vcf_file}")
    loader = VCFLoader(vcf_file)
    variants = loader.load()
    console.print(f"  Variants loaded: {len(variants)}")

    predictor = PathogenicityPredictor()
    with Progress() as progress:
        task = progress.add_task("[cyan]Predicting pathogenicity...", total=len(variants))
        results = predictor.predict_batch(variants, progress_callback=lambda: progress.advance(task))

    pathogenic = [r for r in results if r.score >= threshold]
    benign = [r for r in results if r.score < threshold]

    table = Table(title="Pathogenicity Prediction Results")
    table.add_column("Metric", style="cyan")
    table.add_column("Value", style="green")
    table.add_row("Total variants", str(len(results)))
    table.add_row("Pathogenic (score >= {:.1f})".format(threshold), str(len(pathogenic)))
    table.add_row("Benign (score < {:.1f})".format(threshold), str(len(benign)))
    table.add_row("Mean score", f"{sum(r.score for r in results) / len(results):.4f}")
    console.print(table)

    import pandas as pd
    df = pd.DataFrame([r.to_dict() for r in results])
    df.to_csv(output, sep="\t", index=False)
    console.print(f"[bold green]Results saved → {output}[/bold green]")


@cli.command()
@click.argument("vcf_file", type=click.Path(exists=True))
@click.option("--output", "-o", default="analysis_report.json", help="Output report path.")
def analyze(vcf_file: str, output: str):
    """Run full genomic analysis pipeline (annotate + predict + prioritize)."""
    from genesight.core.engine import AnalysisEngine

    engine = AnalysisEngine()
    console.print(f"[bold]Running full analysis pipeline on:[/bold] {vcf_file}")
    result = engine.run_full_pipeline(vcf_file, output_path=output)
    console.print(f"[bold green]Analysis complete.[/bold green]")
    console.print(f"  Total variants: {result.total_variants}")
    console.print(f"  Novel variants: {result.novel_variants}")
    console.print(f"  Clinically significant: {result.clinically_significant}")
    console.print(f"  High-impact: {result.high_impact}")
    console.print(f"  Report: {output}")


@cli.command()
def list_dbs():
    """List available annotation databases and their versions."""
    from genesight.core.annotator import VariantAnnotator

    annotator = VariantAnnotator()
    dbs = annotator.list_databases()

    table = Table(title="Available Annotation Databases")
    table.add_column("Database", style="cyan")
    table.add_column("Version", style="green")
    table.add_column("Description")
    table.add_column("Variants", justify="right")

    for db in dbs:
        table.add_row(db["name"], db["version"], db["description"], f"{db['variant_count']:,}")

    console.print(table)


if __name__ == "__main__":
    cli()
