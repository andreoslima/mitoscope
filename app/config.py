from pydantic import BaseModel, Field, ConfigDict
from typing import Literal
class Strict(BaseModel):model_config=ConfigDict(extra='forbid')
class Recover(Strict):
    taxon:str=Field('Procellariiformes',min_length=1,max_length=2000)
    search_type:Literal['complete','any','size']='complete'
    min_size:int=Field(15000,ge=1,le=9999999)
    max_records:int=Field(500,ge=1,le=100000)
    batch_size:int=Field(50,ge=1,le=500)
    download:bool=False
    download_all_in_one:bool=False
    export_excel:bool=True
    export_refs:bool=False
class Sample(Strict):
    id:str
    order:int=Field(ge=1)
    selected:bool=True
    highlight:bool=False
    display_organism:str=Field('',max_length=300)
    display_accession:str=Field('',max_length=200)
class MitoBox(Strict):
    samples:list[Sample]=Field(default_factory=list,max_length=3000)
    prefix:str=Field('mitogenome_gene_order_schematic',max_length=160)
    anchor:str=Field('ATP6',max_length=100)
    width_mode:Literal['sqrt','fixed_by_class']='sqrt'
    title:str=Field('',max_length=500)
    subtitle:str=Field('',max_length=500)
    dpi:int=Field(450,ge=72,le=2400)
    format_svg:bool=True
    format_pdf:bool=True
    format_png:bool=False
    format_tiff:bool=False
    format_jpg:bool=False
    legend:bool=False
    scale_note:bool=False
    caption_txt:bool=False
    caption_detail:bool=False
    figure_standard:bool=True
    figure_orientation:bool=False
    orientation_mode:Literal['negative_only','all']='negative_only'
    gene_table:bool=True
    analytics:bool=False
    analytics_all_loaded:bool=True
    analytics_tsv:bool=True
    analytics_xlsx:bool=True
    analytics_plots:bool=False
    analytics_boxplot:bool=True
    analytics_heatmap:bool=True
    analytics_ordination:bool=True
    analytics_intersections:bool=True
    analytics_cluster_heatmap:bool=True
    analytics_plot_svg:bool=False
    analytics_plot_pdf:bool=True
    analytics_plot_png:bool=True
    analytics_plot_tiff:bool=False
    analytics_plot_jpg:bool=False
    analytics_summary_pdf:bool=False
    include_cds:bool=True
    include_rrna:bool=True
    include_trna:bool=True
    include_other:bool=True
    organize_output:bool=True
    selected_gene_labels:list[str]|None=None
    confirm_large:bool=False
    synonyms:dict[str,str]=Field(default_factory=dict,max_length=3000)
