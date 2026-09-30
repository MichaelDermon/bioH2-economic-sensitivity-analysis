# Latin Hypercube Sampling snippet

def is_bounds(value):
    """Return True if value is a numeric (min, max) tuple/list."""
    return (
        isinstance(value, (tuple, list))
        and len(value) == 2
        and all(isinstance(x, (int, float)) for x in value)
    )


def lhs_1d(vmin, vmax, n, rng):
    """Generate one-dimensional Latin Hypercube samples."""
    intervals = [(i / n, (i + 1) / n) for i in range(n)]
    samples = []

    for lo, hi in intervals:
        u = rng.uniform(lo, hi)
        x = vmin + u * (vmax - vmin)
        samples.append(x)

    rng.shuffle(samples)
    return samples


def flatten_bounds(d, prefix=""):
    """
    Recursively find all entries defined as (min, max).
    Returns a flat dict:
    {
        "streams.feed_LCB.Water": (0.05, 0.20),
        "units.pretreatment.temperature_C": (130, 160),
        ...
    }
    """
    bounds = {}

    for key, value in d.items():
        full_key = f"{prefix}.{key}" if prefix else key

        if isinstance(value, dict):
            bounds.update(flatten_bounds(value, full_key))
        elif is_bounds(value):
            bounds[full_key] = tuple(value)

    return bounds


def set_by_dotted_path(d, dotted_key, value):
    """Set a nested dictionary value using a dotted path."""
    keys = dotted_key.split(".")
    ref = d
    for key in keys[:-1]:
        ref = ref[key]
    ref[keys[-1]] = value


def get_by_dotted_path(d, dotted_key):
    """Get a nested dictionary value using a dotted path."""
    keys = dotted_key.split(".")
    ref = d
    for key in keys:
        ref = ref[key]
    return ref


def build_sample_from_template(template, sampled_values):
    """
    Deep-copy the template and replace only the sampled (min, max) entries
    with scalar sampled values.
    """
    sample = copy.deepcopy(template)

    for dotted_key, sampled_value in sampled_values.items():
        set_by_dotted_path(sample, dotted_key, sampled_value)

    return sample


def normalize_composition(comp_dict):
    """Normalize dictionary values so they sum to 1."""
    total = sum(comp_dict.values())
    if total <= 0:
        raise ValueError("Composition total must be > 0.")
    return {k: v / total for k, v in comp_dict.items()}


def normalize_feed_block(sample, feed_path="streams.feed_LCB"):
    """
    Normalize the selected feed block so the component fractions sum to 1.
    """
    feed_block = get_by_dotted_path(sample, feed_path)
    normalized = normalize_composition(feed_block)

    for key, value in normalized.items():
        feed_block[key] = value

    return sample


def flatten_dict(d, prefix=""):
    """
    Flatten a nested dictionary into one row-friendly flat dictionary.
    Example:
    {
        "streams": {"feed_LCB": {"Water": 0.1}}
    }
    ->
    {"streams.feed_LCB.Water": 0.1}
    """
    flat = {}

    for key, value in d.items():
        full_key = f"{prefix}.{key}" if prefix else key

        if isinstance(value, dict):
            flat.update(flatten_dict(value, full_key))
        else:
            flat[full_key] = value

    return flat


def generate_lhs_samples(
    template_dict,
    n_samples=4000,
    seed=42,
    normalize_feed=True,
    feed_path="streams.feed_LCB",
):
    """
    Generate:
    1. a list of nested sampled dictionaries
    2. a flat pandas DataFrame of the same samples
    """
    rng = random.Random(seed)

    # Find all sampleable parameters
    bounds_dict = flatten_bounds(template_dict)

    # Generate LHS values for each sampleable parameter
    lhs_values = {}
    for dotted_key, (vmin, vmax) in bounds_dict.items():
        lhs_values[dotted_key] = lhs_1d(vmin, vmax, n_samples, rng)

    nested_samples = []
    flat_rows = []

    for i in range(n_samples):
        sampled_values = {
            dotted_key: lhs_values[dotted_key][i]
            for dotted_key in bounds_dict.keys()
        }

        sample = build_sample_from_template(template_dict, sampled_values)

        if normalize_feed:
            sample = normalize_feed_block(sample, feed_path=feed_path)

        nested_samples.append(sample)
        flat_rows.append(flatten_dict(sample))

    df = pd.DataFrame(flat_rows)
    return nested_samples, df

def generate_NPV_samples(Lhs_data, sys, sulfuric_acid_dilute, enzyme_stream,
                         Enzymatic_CSTR, feed_LCB, Acid_reactor, Neutral_CSTR,
                         ammonia, bacteria, Fermentation, Separator5, CaOH2,
                         hcl, naoh_stream, H_sol):
                           npv_list = []
                           counter = 0
                           for row in Lhs_data[1].to_dict("records"):
                           counter += 1
                           npv = set_param(row, sys, sulfuric_acid_dilute, enzyme_stream, Enzymatic_CSTR,
                                           feed_LCB, Acid_reactor, Neutral_CSTR, ammonia, bacteria, Fermentation,
                                           Separator5, CaOH2, hcl, naoh_stream, H_sol)
                           npv_list.append(npv)
                           npv_data = pd.DataFrame(npv_list)
                           return (npv_data)



