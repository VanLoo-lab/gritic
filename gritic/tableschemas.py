ROUTE_KEY_COLUMNS = ['Sample_ID', 'Segment_ID', 'Route']
SEGMENT_KEY_COLUMNS = ['Sample_ID', 'Segment_ID']
GAIN_TIMING_KEY_COLUMNS = ['Sample', 'Segment', 'Route', 'Node']
NODE_PHASING_LABELS = ('Major', 'Minor')
TIMING_REPRESENTATION_COLUMN = 'Timing_Representation'
UNIFORM_NO_GAIN_REPRESENTATION = 'Uniform_No_Gain'
ROUTE_PARTICLES_REPRESENTATION = 'Route_Particles'
TIMING_REPRESENTATIONS = (
    UNIFORM_NO_GAIN_REPRESENTATION,
    ROUTE_PARTICLES_REPRESENTATION,
)

# Read-count and phasing groups are sample-wide dictionaries.  Likelihoods are
# stored separately for the sparse set of count-group/copy-number contexts that
# actually occurs.  ``Log_Prob_Mult_*`` and ``Log_Prob_Subclone_*`` columns follow
# COUNT_GROUP_LIKELIHOOD_BASE_COLUMNS in canonical numeric order.
COUNT_GROUP_TABLE_COLUMNS = [
    'Sample_ID',
    'Count_Group_ID',
    'Tumor_Ref_Count',
    'Tumor_Alt_Count',
]

PHASE_GROUP_TABLE_COLUMNS = [
    'Sample_ID',
    'Phase_Group_ID',
    'Count_Group_ID',
    'Phasing',
]

LIKELIHOOD_CONTEXT_TABLE_COLUMNS = [
    'Sample_ID',
    'Likelihood_Context_ID',
    'Major_CN',
    'Minor_CN',
    'Normal_Total_CN',
]

SEGMENT_CONTEXT_TABLE_COLUMNS = [
    'Sample_ID',
    'Segment_ID',
    'Likelihood_Context_ID',
]

COUNT_GROUP_LIKELIHOOD_BASE_COLUMNS = [
    'Sample_ID',
    'Likelihood_Context_ID',
    'Count_Group_ID',
]

SEGMENT_GROUP_TABLE_COLUMNS = [
    'Sample_ID',
    'Segment_ID',
    'Phase_Group_ID',
    'N_Mutations',
]

SEGMENT_METADATA_COLUMNS = [
    'Sample_ID',
    'Segment_ID',
    'Chromosome',
    'Segment_Start',
    'Segment_End',
    'Major_CN',
    'Minor_CN',
    'Total_CN',
    'N_Mutations',
    'Mutation_Rate',
    'WGD_Status',
]

ROUTE_TABLE_COLUMNS = [
    'Sample_ID',
    'Segment_ID',
    'Route',
    TIMING_REPRESENTATION_COLUMN,
    'Chromosome',
    'Segment_Start',
    'Segment_End',
    'Major_CN',
    'Minor_CN',
    'Total_CN',
    'N_Mutations',
    'Mutation_Rate',
    'Inference_Route',
    'Probability',
    'Probability_SE',
    'Penalized_Probability',
    'Penalized_Probability_SE',
    'Average_N_Events',
    'Average_Pre_WGD_Losses',
    'Average_Post_WGD_Losses',
    'Time',
    'Density',
    'WGD_Status',
    'WGD_Timing',
    'WGD_Timing_CI_Low',
    'WGD_Timing_CI_High',
]

GAIN_TIMING_TABLE_COLUMNS = GAIN_TIMING_KEY_COLUMNS + [
    'Inference_Route',
    'Node_Phasing',
    'Timing',
    'Timing_Mean',
    'Timing_Std',
    'Timing_CI_Low',
    'Timing_CI_High',
    'Interval_SE',
]

GRITIC_PRECISION_SUFFIX = '_gritic_precision.tsv'
GRITIC_PRECISION_METHOD = 'delete_one_population_jackknife'
GRITIC_PRECISION_STATUSES = ('met', 'unmet', 'undefined')
GRITIC_PRECISION_KEY_COLUMNS = ('Sample_ID', 'Segment', 'Route', 'Node')
GRITIC_PRECISION_COLUMNS = (
    'Sample_ID',
    'Segment',
    'Route',
    'Node',
    'Node_Phasing',
    'Route_Probability',
    'Penalized_Route_Probability',
    'Route_Higher_Probability_Mass',
    'Penalized_Route_Higher_Probability_Mass',
    'Interval_SE',
    'Interval_SE_Target',
    'Status',
    'Populations',
    'Draws_Total',
    'Precision_Method',
)

GAIN_DRAW_COLUMNS = SEGMENT_METADATA_COLUMNS + [
    'Posterior_Sample_Index',
    'Route',
    'Node',
    'Node_Phasing',
    'Gain_Timing',
    'Gain_Rank',
    'WGD_Timing',
    'WGD_Rank',
    'Gain_Index',
]

ROUTE_DRAW_COLUMNS = SEGMENT_METADATA_COLUMNS + [
    'Posterior_Sample_Index',
    'Route',
    'WGD_Timing',
    'WGD_Rank',
]

SUMMARY_VALUE_COLUMNS = [
    'Gain_Index',
    'Proportion',
    'Timing_Median',
    'Timing_Mean',
    'Timing_Std',
    'Timing_Low_CI',
    'Timing_High_CI',
    'Pre_WGD_Probability',
    'Post_WGD_Probability',
    'WGD_Timing_Median',
    'WGD_Timing_Mean',
    'WGD_Timing_Std',
    'WGD_Timing_Low_CI',
    'WGD_Timing_High_CI',
]

SUMMARY_COLUMNS = SEGMENT_METADATA_COLUMNS + SUMMARY_VALUE_COLUMNS
