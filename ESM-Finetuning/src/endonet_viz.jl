"""
    EndoNetViz

Visualization reports for the EndoNet ligand-receptor table.

Every function takes the ORIGINAL EndoNet DataFrame (the one that still has the
`hor_cell_name` / `rec_cell_name` columns). Interactions are de-duplicated
internally on (hor_id, rec_id), so you do not have to pre-clean it.

Usage (notebook or script):

    include("endonet_viz.jl")
    using .EndoNetViz

    panorama = plot_panorama(ENData, tissue_categories)
    savefig(panorama, "endonet_panorama.png")

    # or any single panel
    plot_top_receptors(ENData; n = 30)
"""
module EndoNetViz

using DataFrames
using Plots

export unique_interactions,
       plot_top_receptors, plot_top_ligands,
       plot_ligand_distribution, plot_receptor_distribution,
       plot_receptors_per_tissue, plot_panorama

const MISSING_TOKEN = "empty0"

# ------------------------------------------------------------------ helpers --

"One row per ligand-receptor interaction (no cell-type context)."
function unique_interactions(df::AbstractDataFrame)
    pairs = unique(select(df, :hor_id, :hor_name, :rec_id, :rec_name, :rec_gene_name),
                   [:hor_id, :rec_id])
    return pairs
end

"Receptor display label: gene name when known, else receptor name."
function receptor_label(gene, name)
    g = strip(string(gene))
    return (g == MISSING_TOKEN || isempty(g)) ? string(name) : g
end

"Make labels unique by appending a counter, so Plots does not merge bars."
function uniquify(labels::Vector{String})
    seen = Dict{String,Int}()
    out = similar(labels)
    for (i, l) in enumerate(labels)
        seen[l] = get(seen, l, 0) + 1
        out[i] = seen[l] == 1 ? l : string(l, " (", seen[l], ")")
    end
    return out
end

"Horizontal top-n bar chart from a labels/values pair, largest on top."
function hbar(labels, values; title, xlabel = "Count", color = :steelblue, fontsize = 6)
    # numeric positions + explicit tick labels: string categories on a
    # horizontal bar chart are drawn on the wrong axis by some Plots versions
    labs = uniquify(string.(labels))
    k = length(labs)
    bar(1:k, values;
        orientation = :h, yflip = true, legend = false,
        yticks = (1:k, labs), ylims = (0.4, k + 0.6),
        title = title, xlabel = xlabel, color = color,
        ytickfontsize = fontsize, titlefontsize = 10,
        left_margin = 4Plots.mm, linecolor = :white)
end

"Bar chart of how many items have degree 1, 2, ... n."
function degree_distribution(counts::Vector{Int}; title, xlabel, ylabel, color)
    xs = sort(unique(counts))
    ys = [count(==(x), counts) for x in xs]
    bar(xs, ys;
        legend = false, title = title, xlabel = xlabel, ylabel = ylabel,
        color = color, linecolor = :white, titlefontsize = 10)
end

# ------------------------------------------------------------------- panels --

"Top-n receptors by number of distinct ligands that bind them."
function plot_top_receptors(df; n = 30)
    pairs = unique_interactions(df)
    g = combine(groupby(pairs, :rec_id),
                nrow => :n,
                [:rec_gene_name, :rec_name] => ((g, nm) -> receptor_label(first(g), first(nm))) => :label)
    sort!(g, :n, rev = true)
    top = first(g, n)
    hbar(top.label, top.n; title = "Top $n receptors", xlabel = "Distinct ligands", color = :steelblue)
end

"Top-n ligands by number of distinct receptors they act on."
function plot_top_ligands(df; n = 30)
    pairs = unique_interactions(df)
    g = combine(groupby(pairs, :hor_id), nrow => :n, :hor_name => first => :label)
    sort!(g, :n, rev = true)
    top = first(g, n)
    hbar(top.label, top.n; title = "Top $n ligands", xlabel = "Distinct receptors", color = :darkorange)
end

"How many ligands have 1, 2, ... n receptors."
function plot_ligand_distribution(df)
    pairs = unique_interactions(df)
    counts = combine(groupby(pairs, :hor_id), nrow => :n).n
    degree_distribution(counts; title = "Receptors per ligand",
                        xlabel = "Receptors per ligand", ylabel = "Number of ligands",
                        color = :darkorange)
end

"How many receptors have 1, 2, ... n ligands."
function plot_receptor_distribution(df)
    pairs = unique_interactions(df)
    counts = combine(groupby(pairs, :rec_id), nrow => :n).n
    degree_distribution(counts; title = "Ligands per receptor",
                        xlabel = "Ligands per receptor", ylabel = "Number of receptors",
                        color = :steelblue)
end

"""
Distinct receptors expressed in each major tissue type.

`tissue_categories` is the Dict{String,Vector{String}} of category => cell names.
A receptor counts once per tissue, but may appear in several tissues. Cell names
listed under more than one category are assigned to the first one found.
"""
function plot_receptors_per_tissue(df, tissue_categories)
    cell_to_cat = Dict{String,String}()
    for cat in sort(collect(keys(tissue_categories))), cell in tissue_categories[cat]
        haskey(cell_to_cat, cell) || (cell_to_cat[cell] = cat)
    end

    cats = get.(Ref(cell_to_cat), strip.(string.(df.rec_cell_name)), nothing)
    keep = .!isnothing.(cats)
    tmp = DataFrame(rec_id = df.rec_id[keep], category = String.(cats[keep]))
    g = combine(groupby(unique(tmp), :category), nrow => :n)
    # include categories with zero receptors
    for cat in keys(tissue_categories)
        cat in g.category || push!(g, (cat, 0))
    end
    sort!(g, :n, rev = true)
    hbar(g.category, g.n; title = "Receptors per tissue type",
         xlabel = "Distinct receptors", color = :seagreen, fontsize = 8)
end

# ----------------------------------------------------------------- panorama --

"Text-only summary panel."
function summary_panel(df)
    pairs = unique_interactions(df)
    txt = join([
        "EndoNet summary",
        "",
        "Rows in table:          $(nrow(df))",
        "Unique interactions:    $(nrow(pairs))",
        "Unique ligands:         $(length(unique(pairs.hor_id)))",
        "Unique receptors:       $(length(unique(pairs.rec_id)))",
        "Receptors w/o UniProt:  $(length(unique(df.rec_id[df.rec_uniprot .== MISSING_TOKEN])))",
    ], "\n")
    p = plot(; framestyle = :none, legend = false, xlims = (0, 1), ylims = (0, 1),
             ticks = nothing)
    annotate!(p, 0.05, 0.5, Plots.text(txt, 11, :left, :black, "Courier"))
    return p
end

"""
    plot_panorama(df, tissue_categories; n = 30, size = (1800, 1600))

All reports in one figure (3 x 2 grid). Returns the combined plot; save it with
`savefig(p, "panorama.png")`.
"""
function plot_panorama(df, name; n = 30, size = (1800, 1600))
    tissue_categories = define_tissue_types()
    plot(
        plot_top_receptors(df; n = n),
        plot_top_ligands(df; n = n),
        plot_receptor_distribution(df),
        plot_ligand_distribution(df),
        plot_receptors_per_tissue(df, tissue_categories),
        summary_panel(df);
        layout = (3, 2), size = size, margin = 5Plots.mm,
        plot_title = name,
    )
end

function define_tissue_types()
    tissue_categories = Dict(
    "Nervous system" => [
        "brain", "hippocampus", "hypothalamus", "arcuate nucleus of hypothalamus",
        "paraventricular nucleus of hypothalamus", "periventricular nucleus of hypothalamus",
        "lateral hypothalamic area", "ventromedial nucleus of hypothalamus",
        "suprachiasmatic nucleus of hypothalamus", "supra-optic nucleus",
        "cerebral cortex", "frontal lobe", "isocortex", "cerebellum",
        "cerebellar cortex", "granular layer of cerebellar cortex",
        "dentate nucleus", "amygdaloid body", "substantia nigra",
        "reticular part of substantia nigra", "compact part of substantia nigra",
        "corpus striatum", "nucleus accumbens", "caudate nucleus", "putamen",
        "pallidum", "thalamus", "subthalamic nucleus", "brain stem",
        "medulla oblongata", "tegmentum of mesencephalon", "red nucleus",
        "posterior raphe nucleus of midbrain", "area postrema of pons",
        "dentate gyrus of hippocampus", "pyramidal layer of hippocampus",
        "corpus callosum", "white matter", "olfactory bulb", "pineal cell",
        "retina", "Purkinje cell", "basket cell", "Golgi cell", "neuron",
        "gonadotropin releasing hormone neuron", "astrocyte", "oligodendrocyte",
        "microglial cell in central nervous system",
        "glial cell of central nervous system", "Müllers radial cell of retina",
        "bergmann glia", "dorsal root ganglion", "nerve",
        "peripheral nerve system element", "glial cell of peripheral nervous system",
        "Schwann cell", "choroid plexus of telencephalon",
        "central nerve system element"
    ],

    "Cardiovascular" => [
        "heart", "cardiac muscle", "cardiac myocyte", "atrium of heart",
        "ventricles", "endocardium", "blood vessel", "aorta",
        "left coronary artery", "right coronary artery", "pulmonary vessels",
        "endothelial cell", "vascularendothelial cell",
        "continuous vascular endothelial cell of blood vessels and lymphatics",
        "microvascularendothelial cell", "sinusoidal endothelial cell",
        "umbilical vein endothelial cells", "blood"
    ],

    "Respiratory" => [
        "lung", "bronchi", "bronchial epithelial cell", "trachea",
        "pneumocyte type II", "alveolar macrophage",
        "propria mucosa of bronchus", "muscularis of bronchus"
    ],

    "Renal / urinary" => [
        "kidney", "fetal kidney", "renal cortex", "glomerulus", "podocyte",
        "juxtaglomerular apparatus", "Goormaghtighs cell",
        "distal tubule of nephron", "urinary bladder"
    ],

    "Digestive / hepatobiliary" => [
        "digestive system", "liver", "hepatocyte", "lipocyte of liver",
        "Kupffer cell stellate cell of liver", "cholangiocyte", "gallbladder",
        "stomach", "oxyntic cell of gastric gland", "zymogenic cell of gastric gland",
        "enterochromaffin like cell", "G cell", "D cell",
        "D cell of gastrointestinal tract", "small intestine", "large intestine",
        "colon", "ileum", "jejunum", "duodenum", "duodenal enterocyte",
        "mucosa of small intestine", "mucosa of gastric wall",
        "intestinal smooth muscle cell", "rectum", "caecum", "appendix",
        "oesophagus", "beta cell of islet of Langerhans",
        "alpha cell of islet of Langerhans", "pancreatic islets",
        "acinar cell of pancreas", "pancreas", "major salivary glands",
        "submandibular gland", "pharyngeal epithelial cell"
    ],

    "Endocrine glands" => [
        "adrenal gland", "adrenal cortex", "adrenal medulla", "chromaffin cell",
        "cell of adrenal gland zona glomerulosa",
        "cell of adrenal gland zona fasciculata",
        "cell of adrenal gland zona reticularis", "thyroid gland",
        "parathyroid gland", "chief cell of parathyroid gland",
        "pituitary gland of diencephalon", "adenohypophysis",
        "cell of intermediate pituitary",
        "acidophil somatotroph cell of anterior pituitary",
        "acidophil mammotroph cell of anterior pituitary",
        "basophil corticotroph cell of anterior pituitary",
        "basophil thyrotroph cell of anterior pituitary",
        "basophil gonadotroph cell of anterior pituitary FSH",
        "folliculostellate cell", "pineal cell"
    ],

    "Reproductive" => [
        "ovary", "granulosa cell", "theca cell", "corpus luteum",
        "theca lutein cell", "testis", "Leydig cell of testis",
        "Sertoli cell", "epididymis", "prostate", "uterus",
        "cell of endometrium of uterus", "muscularis of uterus",
        "cervix of uterus", "cervical canal of uterus", "vaginal mucosa",
        "gonads", "mammary gland", "breast"
    ],

    "Immune / hematopoietic" => [
        "immune system", "spleen", "thymus", "thymocyte", "tonsil",
        "lymph node", "lymphoid tissue", "lymphocyte", "T-lymphocyte",
        "B-lymphocyte", "killer cell", "killer T cell", "helper T cell Th1",
        "memory cell T", "monocyte", "macrophage",
        "dendritic cell in lymphoid tissues",
        "dendritic cell in lymphoid tissues follicular",
        "neutrophil granulocyte", "eosinophil granulocyte",
        "basophil granulocyte", "mast cell", "leukocyte",
        "peripheral blood leukocytes", "peripheral blood lymphocytes",
        "peripheral blood mononuclear cell (PBMC)", "blood myeloid cell",
        "hematopoietic stem cell", "stromal cell of bone marrow",
        "bone marrow", "monoblast", "myelocyte", "lymphoblast",
        "prolymphocyte", "cell:plasma cell", "red blood cell",
        "platelet", "circulatory system hematopoietic system"
    ],

    "Musculoskeletal" => [
        "skeleton muscle", "muscle", "osteoblast", "osteoclast",
        "osteocyte", "bone", "cartilage", "chondrocyte", "chondroblast",
        "chondroclast", "growth plate", "epiphysis", "smooth muscle",
        "smooth muscle cell"
    ],

    "Integumentary" => [
        "skin", "epidermis", "keratinocyte", "melanocyte", "hair follicle",
        "epithelial hair matrix cell", "sebaceous glands", "sweat glands",
        "eccrine sweat glands", "eccrine gland", "cell of apocrine sweat gland"
    ],

    "Adipose" => [
        "adipose tissue", "fat cell", "fat cell of brown fat", "preadipocyte"
    ],

    "Placental / embryonic" => [
        "placenta", "chorion", "cytotrophoblast",
        "cell of syncytiotrophoblast", "umbilical cord", "umbilical vein",
        "angioblast", "mesodermal cell", "mesenchyme cell",
        "intersomitic vessel"
    ],

    "Epithelial / connective" => [
        "epithelial cell", "epithelial cell with microvilli", "fibroblast",
        "stromal fibroblast", "stromal cell", "peritoneal mesothelial cell",
        "corneal endothelial cell", "retinal pigment epithelium RPE",
        "internal ear", "cochlea", "eye", "nasal mucosa"
    ],

    "Other / unclassified" => [
        "empty0", "parts of human body"
    ]
)
return tissue_categories
end





"""
    EndoNetSmiles

Fill a SMILES string for EVERY ligand in an EndoNet ligand DataFrame.

Two routes, chosen per ligand:

  * hor_uniprot == "empty0"  -> small molecule: look the NAME up in PubChem.
  * hor_uniprot is an accession -> peptide/protein: download the sequence from
    UniProt and convert it to a linear SMILES (no RDKit needed).

Usage

    include("endonet_smiles.jl")
    using .EndoNetSmiles

    ligands = unique(select(cleaned, :hor_id, :hor_name, :hor_uniprot), :hor_id)
    ligands = fill_smiles(ligands)

    # hand corrections (see the docstring of fill_smiles)
    ligands = fill_smiles(ligands;
                          smiles_overrides   = Dict("NO" => "[N]=O"),
                          uniprot_overrides  = Dict("TSH" => "P01222"))

Result columns added: pubchem_cid, sequence, smiles, smiles_source, smiles_status
(`ok`, `review`, `not_found`, `no_sequence`, `bad_residue`, `manual`). Always look at
the rows that are not `ok`.
"""

using CSV, HTTP

export fill_smiles, sequence_to_smiles, pubchem_lookup, uniprot_sequence

const MISSING_TOKEN = "empty0"

# ------------------------------------------------------------ HTTP w/ retry --

function http_get(url; tries = 3, pause = 1.0)
    for t in 1:tries
        try
            r = HTTP.get(url; status_exception = false, readtimeout = 30,
                         headers = ["Accept-Encoding" => "identity",
                                    "User-Agent" => "endonet-smiles/0.1"])
            r.status in (429, 503) && (sleep(pause * t); continue)
            return r
        catch
            t == tries && return nothing
            sleep(pause * t)
        end
    end
    return nothing
end

# ---------------------------------------------------------- peptide -> SMILES --

# One residue = N-term amine ... carbonyl C(=O); residues join as  ...C(=O)N...
const RESIDUE = Dict(
    'G' => "NCC(=O)",
    'A' => "N[C@@H](C)C(=O)",
    'R' => "N[C@@H](CCCNC(=N)N)C(=O)",
    'N' => "N[C@@H](CC(=O)N)C(=O)",
    'D' => "N[C@@H](CC(=O)O)C(=O)",
    'C' => "N[C@@H](CS)C(=O)",
    'E' => "N[C@@H](CCC(=O)O)C(=O)",
    'Q' => "N[C@@H](CCC(=O)N)C(=O)",
    'H' => "N[C@@H](Cc1c[nH]cn1)C(=O)",
    'I' => "N[C@@H]([C@@H](C)CC)C(=O)",
    'L' => "N[C@@H](CC(C)C)C(=O)",
    'K' => "N[C@@H](CCCCN)C(=O)",
    'M' => "N[C@@H](CCSC)C(=O)",
    'F' => "N[C@@H](Cc1ccccc1)C(=O)",
    'P' => "N1CCC[C@H]1C(=O)",
    'S' => "N[C@@H](CO)C(=O)",
    'T' => "N[C@@H]([C@@H](C)O)C(=O)",
    'W' => "N[C@@H](Cc1c[nH]c2ccccc12)C(=O)",
    'Y' => "N[C@@H](Cc1ccc(O)cc1)C(=O)",
    'V' => "N[C@@H](C(C)C)C(=O)",
    'U' => "N[C@@H](C[SeH])C(=O)",
)

"""
    sequence_to_smiles(seq) -> String or nothing

Linear L-peptide SMILES. Returns `nothing` if the sequence has a residue that is not
one of the 20 standard amino acids (plus selenocysteine), e.g. X, B, Z.
Not encoded: disulfide bonds, glycosylation, other modifications, C-terminal amidation.
"""
function sequence_to_smiles(seq::AbstractString)
    s = uppercase(filter(!isspace, seq))
    isempty(s) && return nothing
    all(c -> haskey(RESIDUE, c), s) || return nothing
    return join(RESIDUE[c] for c in s) * "O"
end

# ----------------------------------------------------------------- UniProt --

"Sequence for an accession (full UniProt entry, one chain), or nothing."
function uniprot_sequence(acc::AbstractString; tries = 3)
    # HTTP.jl gets an empty body from rest.uniprot.org for some accessions even though
    # the response is 200, so shell out to curl (ships with macOS and Linux).
    url = "https://rest.uniprot.org/uniprotkb/$(strip(acc)).fasta"
    for t in 1:tries
        body = try
            read(`curl -sL --max-time 30 $url`, String)
        catch
            ""
        end
        if startswith(body, ">")
            seq = join(strip.(filter(l -> !startswith(l, ">"), split(body, '\n'))))
            isempty(seq) || return seq
        elseif occursin("Resource not found", body) || occursin("Error messages", body)
            return nothing                      # real 404, do not retry
        end
        sleep(0.5 * t)
    end
    return nothing
end

# ----------------------------------------------------------------- PubChem --

"""
    pubchem_lookup(name) -> (cid, smiles, n_matches, mol_weight) or nothing

Uses the first match; `n_matches` > 1 means the name was ambiguous.
"""
function pubchem_lookup(name::AbstractString)
    url = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/" *
          HTTP.escapeuri(name) * "/property/SMILES,MolecularWeight/CSV"
    r = http_get(url)
    (r === nothing || r.status != 200) && return nothing
    t = CSV.File(IOBuffer(r.body); types = Dict(:CID => Int, :SMILES => String,
                                                :MolecularWeight => Float64))
    isempty(t) && return nothing
    return (t[1].CID, t[1].SMILES, length(t), t[1].MolecularWeight)
end

# Short all-caps names (TSH, LH, NO, IGF ...) match unrelated compounds in PubChem.
looks_like_abbreviation(name) =
    length(name) <= 4 && occursin(r"^[A-Z0-9\-]+$", name)

# ------------------------------------------------------------------ driver --

"""
    fill_smiles(ligands; smiles_overrides, uniprot_overrides, pubchem_delay = 0.25)

`ligands` needs columns `:hor_name` and `:hor_uniprot`.

* `smiles_overrides`  :: Dict(name => SMILES), used as-is (status `manual`).
* `uniprot_overrides` :: Dict(name => accession), for ligands that have no UniProt in
  EndoNet but are proteins (IL-12, activins, ...). They then follow the sequence route.

Returns a copy with new columns. Lookups are cached per name/accession within the call.
"""
function fill_smiles(ligands::AbstractDataFrame;
                     smiles_overrides = Dict{String,String}(),
                     uniprot_overrides = Dict{String,String}(),
                     pubchem_delay = 0.25)
    df = copy(ligands)
    n = nrow(df)
    df.pubchem_cid    = Vector{Union{Missing,Int}}(missing, n)
    df.sequence       = fill("", n)
    df.smiles         = fill("", n)
    df.smiles_source  = fill("", n)
    df.smiles_status  = fill("", n)

    seq_cache = Dict{String,Union{Nothing,String}}()
    pc_cache  = Dict{String,Any}()

    for i in 1:n
        name = strip(string(df.hor_name[i]))
        acc  = strip(string(df.hor_uniprot[i]))
        acc  = get(uniprot_overrides, name, acc)

        # 1) hand-supplied SMILES
        if haskey(smiles_overrides, name)
            df.smiles[i] = smiles_overrides[name]
            df.smiles_source[i] = "manual"; df.smiles_status[i] = "manual"
            continue
        end

        # 2) protein / peptide route
        if acc != MISSING_TOKEN && !isempty(acc)
            seq = get!(seq_cache, acc) do
                uniprot_sequence(acc)
            end
            isoform_fallback = false
            if seq === nothing && occursin('-', acc)       # e.g. P15692-7 -> P15692
                base = first(split(acc, '-'))
                seq = get!(seq_cache, base) do
                    uniprot_sequence(base)
                end
                isoform_fallback = seq !== nothing
            end
            if seq === nothing
                df.smiles_source[i] = "uniprot"; df.smiles_status[i] = "no_sequence"
                continue
            end
            df.sequence[i] = seq
            smi = sequence_to_smiles(seq)
            df.smiles_source[i] = isoform_fallback ? "uniprot_canonical_isoform" : "uniprot_sequence"
            if smi === nothing
                df.smiles_status[i] = "bad_residue"
            else
                df.smiles[i] = smi
                df.smiles_status[i] = isoform_fallback ? "review" : "ok"
            end
            continue
        end

        # 3) small-molecule route
        hit = get!(pc_cache, name) do
            sleep(pubchem_delay)
            pubchem_lookup(name)
        end
        df.smiles_source[i] = "pubchem"
        if hit === nothing
            df.smiles_status[i] = "not_found"
        else
            cid, smi, nmatch, mw = hit
            df.pubchem_cid[i] = cid
            df.smiles[i] = smi
            df.smiles_status[i] = (nmatch == 1 && mw < 1500 && !looks_like_abbreviation(name)) ?
                                  "ok" : "review"
        end
    end
    return df
end



end # module
