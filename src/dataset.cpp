
#include "../inst/include/strollur.h"
#include "seqreport.h"
#include "dataset.h"
#include "utils.h"

/******************************************************************************/
Dataset::Dataset(string name) : datasetName(std::move(name)) {
    isAligned = false;
    hasSequenceData = false;
    hasSequenceTaxonomy = false;
    sortNeeded = true;
    hasList = false;
    numUnique = 0;
    uniqueBad = 0;
    alignmentLength = 0;
    fastq_format = "illumina1.8+";
}
/******************************************************************************/
Dataset::Dataset(const Dataset& dataset) {

    // public
    datasetName = dataset.datasetName;
    isAligned = dataset.isAligned;
    alignmentLength = dataset.alignmentLength;
    hasSequenceData = dataset.hasSequenceData;
    hasSequenceTaxonomy = dataset.hasSequenceTaxonomy;
    numUnique = dataset.numUnique;

    // private
    names = dataset.names;
    seqs = dataset.seqs;
    comments = dataset.comments;
    trashCodes = dataset.trashCodes;

    starts = dataset.starts;
    ends = dataset.ends;
    lengths = dataset.lengths;
    ambigs = dataset.ambigs;
    polymers = dataset.polymers;
    numns = dataset.numns;

    taxonomies = dataset.taxonomies;
    references = dataset.references;
    refIndex = dataset.refIndex;
    seqIndex = dataset.seqIndex;
    tableSeqs = dataset.tableSeqs;

    badAccnos = dataset.badAccnos;
    uniqueBad = dataset.uniqueBad;
    hasList = dataset.hasList;
    sortNeeded = dataset.sortNeeded;
    fastq_format = dataset.fastq_format;
    quality_scores = dataset.quality_scores;

    count.clone(dataset.count);

    for (const auto & binTable : dataset.binTables) {
        BinTable table;
        table.clone(binTable);
        binTables.push_back(table);
    }

    reports = dataset.reports;
}
/******************************************************************************/
void Dataset::loadFromSerialized(Rcpp::RawVector serializedDataset) {
    const std::string serialized_data(reinterpret_cast<const char*>(serializedDataset.begin()),
                                serializedDataset.size());
    std::stringstream ss(serialized_data);
    {
        cereal::BinaryInputArchive iarchive(ss);
        iarchive(*this);
    }
    sortNeeded = true;
}
/******************************************************************************/
Dataset::~Dataset() {}
/******************************************************************************/
void Dataset::clear() {
        datasetName = "";
        isAligned = false;
        hasSequenceData = false;
        hasSequenceTaxonomy = false;
        sortNeeded = true;
        hasList = false;
        numUnique = 0;
        uniqueBad = 0;
        alignmentLength = 0;
        fastq_format = "illumina1.8+";

        // sequence data
        names.clear();
        seqs.clear();
        comments.clear();
        trashCodes.clear();

        // sequence summary data
        starts.clear();
        ends.clear();
        lengths.clear();
        ambigs.clear();
        polymers.clear();
        numns.clear();
        quality_scores.clear();

        // sequence taxonomy assignments
        taxonomies.clear();

        // maps sequence name to index in vectors
        seqIndex.clear();
        refIndex.clear();
        tableSeqs.clear();

        badAccnos.clear();
        count.clear();
        binTables.clear();
        references.clear();
        reports.clear();
}
/******************************************************************************/
Rcpp::List Dataset::exportDataset(){

    sortDataset();

    Rcpp::List results = Rcpp::List::create();
    vector<string> resultsLabels;

    if (hasSequenceData) {
        // sequence data.frame
        // ids, names, seqs, comments(optional), quality_scores (optional)
        // trashCodes, taxonomies(optional), tableSeqs
        Rcpp::DataFrame sequenceData = Rcpp::DataFrame::create();
        vector<string> sequenceDataLabels;

        sequenceData.push_back(getIndexes(names));
        sequenceDataLabels.push_back("sequence_id");
        sequenceData.push_back(names);
        sequenceDataLabels.push_back("sequence_name");

        if (!allBlank(seqs)) {
            sequenceData.push_back(seqs);
            sequenceDataLabels.push_back("sequence");
            if (!quality_scores.empty()) {
                Rcpp::List qualityList = Rcpp::wrap(quality_scores);
                qualityList.attr("class") = "AsIs";
                qualityList.attr("fastq_format") = fastq_format;
                sequenceData.push_back(qualityList);
                sequenceDataLabels.push_back("quality_score");
            }
        }
        if (!allBlank(comments)) {
            sequenceData.push_back(comments);
            sequenceDataLabels.push_back("comment");
        }
        if (!allBlank(taxonomies)) {
            sequenceData.push_back(taxonomies);
            sequenceDataLabels.push_back("taxonomy");
        }

        if (!allBlank(trashCodes)) {
            sequenceData.push_back(trashCodes);
            sequenceDataLabels.push_back("trash_code");
        }
        sequenceData.push_back(tableSeqs);
        sequenceDataLabels.push_back("include_sequence");

        sequenceData.attr("names") = sequenceDataLabels;

        results.push_back(sequenceData);
        resultsLabels.push_back("sequence_data");

        // only create sequence report if its not blank
        if (!allBlank(seqs)) {

            // sequence report data.frame
            // starts, ends, lengths, ambigs, polymers, numns
            Rcpp::DataFrame sequenceReport = Rcpp::DataFrame::create(
                Rcpp::Named("sequence_id") = getIndexes(names),
                Rcpp::_["start"] = starts,
                Rcpp::_["end"] = ends,
                Rcpp::_["length"] = lengths,
                Rcpp::_["ambig"] = ambigs,
                Rcpp::_["longest_homopolymer"] = polymers,
                Rcpp::_["num_n"] = numns);

            results.push_back(sequenceReport);
            resultsLabels.push_back("sequence_report");
        }

        // count_data(id, abundance, sample, treatment)
        results.push_back(count.getAbundanceTable(names,
                                                  getIndexes(names),
                                                  "sequence", false));
        resultsLabels.push_back("sequence_abundance_table");
    }

    Rcpp::DataFrame sdists = sampleDists.getSparseDistances(count, true);
    if (sdists.size() != 0) {
        results.push_back(sdists);
        resultsLabels.push_back("sample_distance_table");
    }

    // sequence bin table
    for (BinTable& binTable : binTables) {
        // create bin taxonomy if needed
        fillTaxReport(binTable.label);

        Rcpp::List binList = binTable.exportBinTable(count);
        vector<string> binListNames = binList.attr("names");

        for (int i = 0; i < static_cast<int>(binList.size()); i++) {
            results.push_back(binList[i]);
            resultsLabels.push_back(binTable.label+"_"+binListNames[i]);
        }
    }

    if (!references.empty()) {
        results.push_back(getReferences());
        resultsLabels.push_back("resource_reference");
    }

    if (!reports.empty()) {
        for (auto it = reports.begin(); it != reports.end(); it++) {
            results.push_back(getReports(it->first));
            resultsLabels.push_back(it->first);
        }
    }

    results.attr("names") = resultsLabels;
    return results;
}
/******************************************************************************/
double Dataset::addReferences(const vector<Reference>& refs) {
    // check for existing reference of same name.
    // If exists, message and update, otherwise add
    int numAdded = 0;
    for (Reference ref : refs) {

        auto index = refIndex.find(ref.name);
        if (index != refIndex.end()) {
            string message = "The dataset already contains a resource_reference ";
            message += "named '" + ref.name + "', overwriting existing reference.";
            Rcpp::Rcout << endl << message << endl << endl;

            references[index->second] = ref;
        }else {
            refIndex[ref.name] = references.size();
            references.push_back(ref);
            numAdded++;
        }
    }

    sortNeeded = true;

    return static_cast<double>(numAdded);
}
/******************************************************************************/
void Dataset::addReport(Rcpp::DataFrame& report, const string& type) {
    const auto it = reports.find(type);

    //Rcpp::CharacterVector pristine_names = report.attr("names");

    if (it == reports.end()) {
        // this is a new report
        reports[type].addReport(report);
    }else{
        it->second.addReport(report);
    }

    sortNeeded = true;
}
/******************************************************************************/
double Dataset::addSequences(const vector<string>& n,
                             vector<string> s,
                             vector<string> c) {

    sortNeeded = true;

    // must provide the same number of names and seqs
    if (s.empty()) {
        s.resize(n.size(), "");
    }

    // for sanity check to flag duplicate names
    set<string> existingNames = toSet(names);

    // add to seqIndex
    int numSeqs = static_cast<int>(names.size());
    vector<int> countNames;
    for (const auto& seqName : n) {
        // duplicate name
        if (existingNames.count(seqName) != 0) {
            string message = "The dataset already contains a sequence or bin named '";
            message +=  seqName + "', sequence and bin names must be unique.";
            throw Rcpp::exception(message.c_str());
        }
        existingNames.insert(seqName);
        countNames.push_back(numSeqs);
        seqIndex[seqName] = numSeqs;
        numSeqs++;
    }

    // add to count
    count.add(countNames);
    countNames.clear();

    // add to names
    names.insert(names.end(), n.begin(), n.end());

    // add to seqs - toUpper and U -> T
    for (string& seq : s) {
        toUpper(seq);
        std::replace(seq.begin(), seq.end(), 'U', 'T');
    }
    seqs.insert(seqs.end(), s.begin(), s.end());

    // innocent
    vector<bool> ts(n.size(), true);
    tableSeqs.insert(tableSeqs.end(), ts.begin(), ts.end());

    if (c.empty()) {
        c.resize(n.size(), "");
    }
    // add to comments
    comments.insert(comments.end(), c.begin(), c.end());

    // blank trash code because we assume seqs are "good"
    vector<string> t(n.size(), "");
    trashCodes.insert(trashCodes.end(), t.begin(), t.end());

   // add calcs for starts, ends, lengths, ambigs, polymers, numns
    SeqReport report;
    report.addReports(s, starts, ends, lengths, ambigs, polymers, numns);

    // set isAligned and aligned length
    getAlignedLength();

    // add to "good" sequence count - giving preference to binTable
    numUnique += static_cast<double>(n.size());

    hasSequenceData = true;

    return static_cast<double>(n.size());
}
/******************************************************************************/
// assumes sequence data has been added, just checks for matched lengths
double Dataset::assignQualityScores(const vector<string>& n,
                                 const vector<vector<int>>& s,
                                 const string& format) {

    fastq_format = format;

    const vector<string> uniqueNames = unique(n);

    // are there assignments for all seqs in the dataset
    if (uniqueNames.size() != static_cast<size_t>(numUnique)){
        string message = "The dataset contains ";
        message += toString(numUnique) + " sequences, but you are adding ";
        message += toString(uniqueNames.size()) + " quality scores. All sequences ";
        message += "in the dataset must be assigned quality scores.\n\n";
        throw Rcpp::exception(message.c_str());
    }

    // allocate space
    if (quality_scores.size() != names.size()) {
        quality_scores.resize(names.size());
    }

    double numQualityAssigned = 0;
    for (size_t i = 0; i < n.size(); i++) {

        auto it = seqIndex.find(n[i]);

        if (it != seqIndex.end()) {

            const int index = it->second;
            numQualityAssigned++;

            // update quality_scores
            if (s[i].size() == seqs[i].length()) {
                quality_scores[index] = s[i];
            }else {
                string message = n[i] + " has a sequence length of " + toString(seqs[i].length());
                message += ", but " + toString(s[i].size()) + " quality scores have been provided.";
                quality_scores.clear();
                fastq_format = "illumina1.8+";
                throw Rcpp::exception(message.c_str());
            }
        }else{
            string message = n[i] + " is not in your dataset,";
            message += " ignoring.";
            Rcpp::Rcout << endl << message << endl;
        }
    }

    return numQualityAssigned;
}
/******************************************************************************/
double Dataset::assignBins(const vector<string>& binIds,
                            vector<float> abunds,
                            vector<string> samples,
                            vector<string> seqIds, const string& type) {

    sortNeeded = true;
    double numBinsAdded = 0;
    int binTableIndex = getBinTableIndex(type);

    // new table type
    if (binTableIndex == -1) {
        BinTable binTable;
        binTable.label = type;
        binTableIndex = static_cast<int>(binTables.size());
        binTables.push_back(binTable);
    }

    if (seqIds.empty()) {
        seqIds = binIds;

        // if you have already added sequences,
        // and are now adding shared or rabund data
        // make sure the binIds are in the dataset.
        if (hasSequenceData) {

            for (const auto & binId : binIds) {

                auto it = seqIndex.find(binId);
                if (it == seqIndex.end()) {
                    string message = "The dataset does not contain a ";
                    message += "sequence named " + binId + ". If you have ";
                    message += "already added sequence data, you cannot add abundance";
                    message += " only bin assignments.\n";
                    throw Rcpp::exception(message.c_str());
                }
            }
        }
    }else{
        hasList = true;
    }

    // if you don't have sequence data, but are adding seq_names for bins,
    // add seqs, add abundances if provided
    if (!hasSequenceData) {

        const vector<string> uniqueSeqIds = unique(seqIds);
        addSequences(uniqueSeqIds);

        // if the abundances are provided then use them
        if (!abunds.empty()) {
            assignSequenceAbundance(seqIds, abunds, samples);
        }
    }
    abunds.clear();
    samples.clear();

    numBinsAdded = binTables[binTableIndex].assignBins(count, binIds,
                                                       getIndexes(seqIds));

    return numBinsAdded;
}
/******************************************************************************/
double Dataset::assignBinRepresentativeSequences(const vector<string>& binNames,
                                                 const vector<string>& repNames,
                                                 const string& type){
    double repAssigned = 0;

    if (hasBinTable(type)) {

        if (!hasSequenceData) {
            addSequences(repNames);
        }

        repAssigned = binTables[getBinTableIndex(type)].assignRepresentativeSequences(binNames, getIndexes(repNames));
    }else{
        string message = "The dataset does not contain '" + type;
        message += "' bin_types, ignoring.";
        Rcpp::Rcout << endl << message << endl;
    }

    sortNeeded = true;
    return repAssigned;
}
/******************************************************************************/
double Dataset::assignBinTaxonomyTidy(const vector<string>& bin_names,
                                      const vector<int>& levels,
                                      const vector<string>& taxons,
                                      const vector<float>& confidences,
                                      const string& type) {

    double numBinTaxonomiesAdded = 0;

    if (hasBinTable(type)) {

        // allocate space
        auto numBins = binTables[getBinTableIndex(type)].getNumBins(count);
        vector<string> bin_taxonomies(numBins);

        string assembledTax = "";
        auto index = 0;
        for (size_t i = 0; i < levels.size(); i++) {

            // start of new sequences taxonomies, ignore first one
            if ((levels[i] == 1) && (i != 0)) {
                // update last sequences full taxonomy
                bin_taxonomies[index] = assembledTax;
                assembledTax = "";
                index++;

                assembledTax = taxons[i] + "(" + toString(confidences[i]) + ");";
            }else{
                assembledTax += taxons[i] + "(" + toString(confidences[i]) + ");";
            }
        }

        // update last bins full taxonomy
        bin_taxonomies[index] = assembledTax;

        numBinTaxonomiesAdded = binTables[getBinTableIndex(type)].assignTaxonomy(unique(bin_names), bin_taxonomies);
        sortNeeded = true;
    }

    return numBinTaxonomiesAdded;
}
/******************************************************************************/
double Dataset::assignSampleDistances(const vector<string>& sample1,
                             const vector<string>& sample2,
                             const vector<float>& distances) {
    sampleDists.load(sample1, sample2, distances);
    return (double) sample1.size();
}
/******************************************************************************/
double Dataset::assignBinTaxonomy(const vector<string>& binIds,
                                  const vector<string>& taxs,
                                  const string& type) {

    double numBinTaxonomiesAdded = 0;

    if (hasBinTable(type)) {
        numBinTaxonomiesAdded = binTables[getBinTableIndex(type)].assignTaxonomy(binIds, taxs);
        sortNeeded = true;
    }

    return numBinTaxonomiesAdded;
}
/******************************************************************************/
double Dataset::assignTreatments(const vector<string>& samples,
                                 const vector<string>& treatments) {
    sortNeeded = true;
    return count.assignTreatments(samples, treatments);
}
/******************************************************************************/
// names, abundances, samples(optional), treatments(optional)
// assumes same size
double Dataset::assignSequenceAbundance(const vector<string>& ids,
                                        const vector<float>& abunds,
                                        const vector<string>& samples,
                                        const vector<string>& treatments) {
    sortNeeded = true;
    double numSeqsAssigned = 0;

    const vector<string> uniqueNames = unique(ids);

    // are there assignments for all seqs in the dataset
    if (uniqueNames.size() != static_cast<size_t>(numUnique)){
        string message = "The dataset contains ";
        message += toString(numUnique) + " sequences, but you assigned ";
        message += toString(uniqueNames.size()) + " sequences. All sequences ";
        message += "in the dataset must be assigned abundances.\n\n";
        throw Rcpp::exception(message.c_str());
    }

    vector<int> idIndexes = getIndexes(ids);

    numSeqsAssigned = count.assignAbundance(idIndexes, abunds,
                                            samples, treatments);

    return numSeqsAssigned;
}
/******************************************************************************/
string Dataset::degapSeq(const string& sequence) const{
    string degappedSeq = sequence;

    degappedSeq.erase(
        std::remove_if(degappedSeq.begin(), degappedSeq.end(),
                       [=](char c) {
                           return c == '-' || c == '.';
                       }
        ),
        degappedSeq.end()
    );

    return degappedSeq;
}
/******************************************************************************/
double Dataset::assignSequenceTaxonomyTidy(const vector<string>& sequence_names,
                                            const vector<int>& levels,
                                            const vector<string>& taxes,
                                            const vector<float>& confidences) {
    double numSeqsTaxonomyAssigned = 0;
    sortNeeded = true;

    if (!hasSequenceData) {
        addSequences(unique(sequence_names));
    }

    // allocate space
    if (taxonomies.size() != names.size()) {
        taxonomies.resize(names.size(), "");
    }

    string assembledTax = "";
    int index = -1;
    // get first index
    if (!sequence_names.empty()) {
        auto it = seqIndex.find(sequence_names[0]);

        if (it != seqIndex.end()) {
            numSeqsTaxonomyAssigned++;
            index = it->second;
        }
    }

    for (size_t i = 0; i < levels.size(); i++) {

        // start of new sequences taxonomies, ignore first one
        if ((levels[i] == 1) && (i != 0)) {

            // can occur if last sequence was missing from dataset
            if (index != -1) {
                // update last sequences full taxonomy
                taxonomies[index] = assembledTax;
                assembledTax = "";
            }

            auto it = seqIndex.find(sequence_names[i]);

            if (it != seqIndex.end()) {
                numSeqsTaxonomyAssigned++;
                index = it->second;
                assembledTax = taxes[i] + "(" + toString(confidences[i]) + ");";
            }
            else{
                string message = sequence_names[i] + " is not in your dataset,";
                message += " ignoring.";
                Rcpp::Rcout << endl << message << endl;
                index = -1;
            }
        }
        else{
            assembledTax += taxes[i] + "(" + toString(confidences[i]) + ");";
        }
    }

    // get last sequences taxonomy
    if (index != -1) {
        // update last sequences full taxonomy
        taxonomies[index] = assembledTax;
    }

    hasSequenceTaxonomy = true;

    for (auto & binTable : binTables) {
        binTable.runClassify = true;
    }
    return numSeqsTaxonomyAssigned;
}
/******************************************************************************/
double Dataset::assignSequenceTaxonomy(const vector<string>& n,
                                       const vector<string>& t){
    sortNeeded = true;
    double numSeqsTaxonomyAssigned = 0;

    if (!hasSequenceData) {
        addSequences(n);
    }

    // allocate space
    if (taxonomies.size() != names.size()) {
        taxonomies.resize(names.size(), "");
    }

    for (size_t i = 0; i < n.size(); i++) {

        auto it = seqIndex.find(n[i]);

        if (it != seqIndex.end()) {

            const int index = it->second;
            numSeqsTaxonomyAssigned++;

            // update taxonomy
            taxonomies[index] = t[i];
        }else{
            string message = n[i] + " is not in your dataset,";
            message += " ignoring.";
            Rcpp::Rcout << endl << message << endl;
        }
    }

    hasSequenceTaxonomy = true;

    for (auto & binTable : binTables) {
        binTable.runClassify = true;
    }
    return numSeqsTaxonomyAssigned;
}
/******************************************************************************/
/*
 id         level  taxon                 confidence
 seq1     1       Bacteria             100.0
 seq1     2      "Acidobacteria"  99.8
 seq1     3      Holophagae        99.8
 seq1     4      Holophagales      95.0
 seq1     5      Holophagaceae   90.0
 seq1     6      Holophaga           87.0
 seq2 ...
 */
const Rcpp::DataFrame Dataset::fillTaxReport(const string& mode) {

    vector<string> ids, taxes;

    if (mode != "sequence") {
        if (hasBinTable(mode)) {
            const int binTableIndex = getBinTableIndex(mode);

            // no sequence or bin taxonomy
            if ((allBlank(taxonomies)) &&
                (!binTables[binTableIndex].hasBinTaxonomy)) {
                return Rcpp::DataFrame::create();
            }else {
                const BinTable bin = binTables.at(binTableIndex);
                ids = binTables[binTableIndex].getIds(count);
                taxes = binTables.at(binTableIndex).getTaxonomies(taxonomies, count);
            }
        }else{
            return Rcpp::DataFrame::create();
        }
    }else {
        ids = getSequenceNames();
        taxes = select(taxonomies, tableSeqs);
    }

    Utils util;
    int maxLevel = 1;

    vector<vector<string> > taxons(taxes.size());
    vector<vector<int> > confidences(taxes.size());
    bool hasConfidences = true;

    // split taxonomy and confidences by level
    for (size_t i = 0; i < taxes.size(); i++) {
        const int numLevels = split(taxes[i], ';',
                              back_inserter(taxons[i]));
        if (numLevels > maxLevel) { maxLevel = numLevels; }

        confidences[i] = util.removeConfidences(taxons[i]);

        if (hasConfidences) {
            if (sum(confidences[i]) == 0) {
                hasConfidences = false;
            }
        }
    }

    taxes.clear();
    const auto taxonSize = static_cast<int>(taxons.size());
    const int taxonLevelsSize = taxonSize * maxLevel;
    vector<string> dfIds(taxonLevelsSize);
    vector<string> dfTaxs(taxonLevelsSize);
    vector<int> levels(taxonLevelsSize);
    vector<int> dfConfidences(taxonLevelsSize);

    for (int i = 0; i < taxonSize; i++) {
        // extend taxonomies to the same level by adding unclassifieds
        util.addUnclassifieds(taxons[i], confidences[i], maxLevel);

        for (int j = 0; j < maxLevel; j++) {
            dfIds[i*maxLevel+j] = ids[i];
            dfTaxs[i*maxLevel+j] = taxons[i][j];
            levels[i*maxLevel+j] = j+1;
            dfConfidences[i*maxLevel+j] = confidences[i][j];
        }
    }

    taxons.clear();
    confidences.clear();

    if (!hasConfidences) {
        Rcpp::DataFrame df = Rcpp::DataFrame::create(
            Rcpp::Named("sequence_name") = dfIds,
            Rcpp::_["level"] = levels,
            Rcpp::_["taxonomy"] = dfTaxs);

        if (mode != "sequence") {
            vector<string> newNames = {"bin_name", "level", "taxonomy"};
            df.attr("names") = newNames;
        }

        return df;
    }

    Rcpp::DataFrame df = Rcpp::DataFrame::create(
        Rcpp::Named("sequence_name") = dfIds,
        Rcpp::_["level"] = levels,
        Rcpp::_["taxonomy"] = dfTaxs,
        Rcpp::_["confidence"] = dfConfidences);

    if (mode != "sequence") {
        vector<string> newNames = {"bin_name", "level",
                                   "taxonomy", "confidence"};
        df.attr("names") = newNames;
    }

    return df;
}
/******************************************************************************/
int Dataset::getAlignedLength() {
    set<int> seqLengths;
    for (size_t i = 0; i < seqs.size(); i++) {
        // is this a "good" seq
        if (tableSeqs[i]) {
            seqLengths.insert(static_cast<int>(seqs[i].length()));
        }
    }

    if (seqLengths.size() == 1) {
        isAligned = true;
        alignmentLength = *(seqLengths.begin());

        if (alignmentLength == 0) {
            isAligned = false;
            alignmentLength = -1;
        }
    }else{
        isAligned = false;
        alignmentLength = -1;
    }
    return alignmentLength;
}
/******************************************************************************/
// fastq data.frame 3 columns, sequence_name, sequence, quality_score
Rcpp::DataFrame Dataset::getFastqReport() const {

    if (!quality_scores.empty()) {

        Rcpp::DataFrame sequenceData = Rcpp::DataFrame::create();
        vector<string> sequenceDataLabels = {"sequence_name", "sequence",
                                             "quality_score"};

        sequenceData.push_back(getSequenceNames());
        sequenceData.push_back(getSequences());

        Rcpp::List qualityList = Rcpp::wrap(getSequenceQualityScores());
        qualityList.attr("class") = "AsIs";
        qualityList.attr("fastq_format") = fastq_format;
        sequenceData.push_back(qualityList);
        sequenceData.attr("names") = sequenceDataLabels;

        return sequenceData;
    }
    return Rcpp::DataFrame::create();
}
/******************************************************************************/
// fastq data.frame 2 columns, sequence_name, quality_score
Rcpp::DataFrame Dataset::getQualityReport() const {

    if (!quality_scores.empty()) {

        Rcpp::DataFrame sequenceData = Rcpp::DataFrame::create();
        vector<string> sequenceDataLabels = {"sequence_name", "quality_score"};

        sequenceData.push_back(getSequenceNames());

        Rcpp::List qualityList = Rcpp::wrap(getSequenceQualityScores());
        qualityList.attr("class") = "AsIs";
        qualityList.attr("fastq_format") = fastq_format;
        sequenceData.push_back(qualityList);
        sequenceData.attr("names") = sequenceDataLabels;

        return sequenceData;
    }
    return Rcpp::DataFrame::create();
}
/******************************************************************************/
// fasta data.frame 2 or 3 columns, sequence_names, sequences, comments
Rcpp::DataFrame Dataset::getFastaReport() const {
    vector<string> n(numUnique, "");
    vector<string> s(numUnique, "");
    vector<string> c(numUnique, "");

    int index = 0;
    for (size_t i = 0; i < tableSeqs.size(); i++) {
        if (tableSeqs[i]) {
            n[index] = names[i];
            s[index] = seqs[i];
            c[index] = comments[i];
            index++;
        }
    }

    if (allBlank(c)) {
        Rcpp::DataFrame df = Rcpp::DataFrame::create(
            Rcpp::Named("sequence_name") = n,
            Rcpp::_["sequence"] = s);

        return df;
    }else{
        Rcpp::DataFrame df = Rcpp::DataFrame::create(
            Rcpp::Named("sequence_name") = n,
            Rcpp::_["sequence"] = s,
            Rcpp::_["comment"] = c);

        return df;
    }
    return Rcpp::DataFrame::create();
}
/******************************************************************************/
// returns indexes of "good" seqs in table
vector<int> Dataset::getIncludedNamesIndexes() const {
    vector<int> included;
    for (int i = 0; i < static_cast<int>(tableSeqs.size()); i++) {
        if (tableSeqs[i]) {
            included.push_back(i);
        }
    }
    return included;
}
/******************************************************************************/
vector<int> Dataset::getIndexes(const vector<string>& ids) const {
    vector<int> indexes(ids.size(), -1);

    for (size_t i = 0; i < ids.size(); i++) {

        auto it = seqIndex.find(ids[i]);
        if (it != seqIndex.end()) {
            indexes[i] = it->second;
        }else{
            string message = "The dataset does not contain a ";
            message += "sequence named " + ids[i] + ".\n";
            throw Rcpp::exception(message.c_str());
        }
    }
    return indexes;
}
/******************************************************************************/
const Rcpp::DataFrame Dataset::getList(const string& type) {
    if (hasBinTable(type) && hasList) {
        return binTables[getBinTableIndex(type)].getList(names);
    }else if ((type == "asv") && (hasSequenceData)) {
        const vector<string> seqIds = getSequenceNames();
        vector<string> asvIds(seqIds.size(), "");
        for (int i = 0; i < static_cast<int>(asvIds.size()); i++) {
            asvIds[i] = "ASV" + toString(i+1);
        }
        assignBins(asvIds, nullFloatVector, nullVector, seqIds, "asv");
        return binTables[getBinTableIndex(type)].getList(names);
    }
    return Rcpp::DataFrame::create();
}
/******************************************************************************/
vector<string> Dataset::getListVector(const string& type) const{
    if (hasBinTable(type)) {
        return binTables[getBinTableIndex(type)].getListVector(names);
    }

    return nullVector;
}
/******************************************************************************/
vector<int> Dataset::getSequenceIndexes(const vector<string>& samples,
                                          const bool distinct) const {
    vector<int> included;
    auto index = 1; // return R index

    // get all "good" names in dataset
    if (samples.empty())  {

        for (size_t i = 0; i < tableSeqs.size(); i++) {
            if (tableSeqs[i]) {
                included.push_back(index);
                index++;
            }
        }
        // get all "good" names in specific set of samples
    }else {

        // all seqs
        for (int i = 0; i < static_cast<int>(tableSeqs.size()); i++) {
            // if "good" seq
            if (tableSeqs[i]) {

                if (!distinct) {
                    // include all the requested samples, but may have
                    // additional samples present
                    if (count.hasSamples(samples, i)) {
                        included.push_back(index);
                    }
                }else {
                    // sequences must have ONLY the samples requested
                    if (identical(count.getSamples(i), samples)) {
                        included.push_back(index);
                    }
                }
                index++;
            }
        }
    }

    return included;
}
/******************************************************************************/
vector<string> Dataset::getSequenceNames(const vector<string>& samples,
                                               const bool distinct) const {
    vector<string> included;

    // get all "good" names in dataset
    if (samples.empty())  {
        for (size_t i = 0; i < tableSeqs.size(); i++) {
            if (tableSeqs[i]) {
                included.push_back(names[i]);
            }
        }
    // get all "good" names in specific set of samples
    }else {

        // all seqs
        for (int i = 0; i < static_cast<int>(tableSeqs.size()); i++) {
            // if "good" seq
            if (tableSeqs[i]) {

                if (!distinct) {
                    // include all the requested samples, but may have
                    // additional samples present
                    if (count.hasSamples(samples, i)) {
                        included.push_back(names[i]);
                    }
                }else {
                    // sequences must have ONLY the samples requested
                    if (identical(count.getSamples(i), samples)) {
                        included.push_back(names[i]);
                    }
                }
            }
        }
    }

    return included;
}
/******************************************************************************/
vector<vector<int> > Dataset::getSequenceQualityScores(const vector<string>& samples,
                                                 const bool distinct) const {
    vector<vector<int> > included;
    if (quality_scores.empty()) {
        return included;
    }

    // get all "good" names in dataset
    if (samples.empty())  {
        for (size_t i = 0; i < tableSeqs.size(); i++) {
            if (tableSeqs[i]) {
                included.push_back(quality_scores[i]);
            }
        }
        // get all "good" names in specific set of samples
    }else {

        // all seqs
        for (int i = 0; i < static_cast<int>(tableSeqs.size()); i++) {
            // if "good" seq
            if (tableSeqs[i]) {

                if (!distinct) {
                    // include all the requested samples, but may have
                    // additional samples present
                    if (count.hasSamples(samples, i)) {
                        included.push_back(quality_scores[i]);
                    }
                }else {
                    // sequences must have ONLY the samples requested
                    if (identical(count.getSamples(i), samples)) {
                        included.push_back(quality_scores[i]);
                    }
                }
            }
        }
    }

    return included;
}

/******************************************************************************/
vector<vector<int> > Dataset::getIndexesBySample(const vector<string>& samples) const {
    vector<vector<int> > result;

    vector<string> temp = samples;
    // return all samples if none specified
    if (samples.empty()) {
        temp = getSamples();
    }

    for (const auto & sample : temp) {
        vector<string> s;
        s.push_back(sample);
        result.push_back(getSequenceIndexes(s));
    }

    return result;
}
/******************************************************************************/
vector<vector<string> > Dataset::getSequenceNamesBySample(vector<string> samples) const {
    vector<vector<string> > result;

    // return all samples if none specified
    if (samples.empty()) {
        samples = getSamples();
    }

    for (const auto & sample : samples) {
        vector<string> s;
        s.push_back(sample);
        result.push_back(getSequenceNames(s));
    }

    return result;
}
/******************************************************************************/
int Dataset::getNumSamples() const{
    return count.getNumSamples();
}
/******************************************************************************/
int Dataset::getNumTreatments() const {
    return count.getNumTreatments();
}
/******************************************************************************/
int Dataset::getNumResourceReferences() const{
    return static_cast<int>(references.size());
}
/******************************************************************************/
// TODO document in module_exports.R
int Dataset::getNumBins(const string& type, const vector<string>& samples,
                              const bool distinct) const{
    constexpr int numBins = 0;

    if (hasBinTable(type)) {
        return binTables[getBinTableIndex(type)].getNumBins(count, samples, distinct);
    }

    return numBins;
}
/******************************************************************************/
vector<string> Dataset::getBinIds(const string& type,
                                        const vector<string>& samples, const bool distinct) const{

    if (hasBinTable(type)) {
        return binTables[getBinTableIndex(type)].getIds(count, samples, distinct);
    }
    return nullVector;
}
/******************************************************************************/
Rcpp::DataFrame Dataset::getBinRepresentativeSequences(const string& type) const {
    if (hasBinTable(type)) {
        return binTables[getBinTableIndex(type)].getRepresentativeSequences(names, seqs);
    }
    return Rcpp::DataFrame::create();
}
/******************************************************************************/
Rcpp::DataFrame Dataset::getBinTaxonomyReport(const string& type) {
    return (fillTaxReport(type));
}
/******************************************************************************/
vector<string> Dataset::getBinTypes() const {
    vector<string> types;

    for (const auto& binTable : binTables) {
        types.push_back(binTable.label);
    }
    return types;
}
/******************************************************************************/
Rcpp::DataFrame Dataset::getBinAbundances(const string& bin_type, const bool bySample) const {

    if (hasBinTable(bin_type)) {
        if (!bySample) {
            return binTables[getBinTableIndex(bin_type)].getRAbund(count);
        }
        return binTables[getBinTableIndex(bin_type)].getShared(count);
    }

    return Rcpp::DataFrame::create();
}
/******************************************************************************/
vector<vector<float>> Dataset::getBinAbundanceBySample(const string bin_type) const {
    if (hasBinTable(bin_type)) {
        return binTables[getBinTableIndex(bin_type)].getSharedVector(count);
    }

    return vector<vector<float>>{};
}
/******************************************************************************/
Rcpp::DataFrame Dataset::getReports(const string& type) {
    Rcpp::DataFrame reportResults = Rcpp::DataFrame::create();

    if (!reports.empty()) {
        const auto it = reports.find(type);

        if (it != reports.end()) {
            if (it->second.hasSequenceNameColumn()) {
                return it->second.getReport(toSet(getSequenceNames()));
            }else {
                return it->second.getReport(nullSet);
            }
        }else{
            string message = "Your dataset does not include a report named ";
            message += type + ", ignoring request.";
            Rcpp::Rcout << endl << message << endl;
        }
    }

    return reportResults;
}
/******************************************************************************/
vector<string> Dataset::getReportTypes() {

    //custom report types
    vector<string> reportTypes = getKeys(reports);

    if (hasSeqs()) {
        //reportTypes.push_back("sequence_data");

        if (!badAccnos.empty()) {
            reportTypes.push_back("sequence_scrap");
        }

        if (!quality_scores.empty()) {
            reportTypes.push_back("fastq");
        }
    }

    if (!quality_scores.empty()) {
        reportTypes.push_back("quality");
    }

    for (auto & binTable : binTables) {
        if (binTable.getScrapReport().size() != 0) {
            reportTypes.push_back("bin_scrap");
            break;
        }
    }

    return reportTypes;
}
/******************************************************************************/
Rcpp::DataFrame Dataset::getReferences() const {

    size_t n = references.size();
    if (n == 0) return Rcpp::DataFrame::create();

    Rcpp::CharacterVector refVendors(n), refNames(n), refMethods(n), refUrls(n),
    refUsages(n), refNotes(n), refVersions(n), refCreationDates(n);
    Rcpp::CharacterVector refParameters(n), refCitations(n);

    for (size_t i = 0; i < n; i++) {
        // Fill strings, defaulting to "NA" if empty
        refVendors[i]    = references[i].vendor.empty()    ? "NA" : references[i].vendor;
        refNames[i]    = references[i].name.empty()    ? "NA" : references[i].name;
        refVersions[i] = references[i].version.empty() ? "NA" : references[i].version;
        refMethods[i]  = references[i].method_url.empty()  ? "NA" : references[i].method_url;
        refUrls[i]     = references[i].documentation_url.empty()     ? "NA" : references[i].documentation_url;
        refUsages[i]   = references[i].usage.empty()   ? "NA" : references[i].usage;
        refNotes[i]   = references[i].note.empty()   ? "NA" : references[i].note;
        refParameters[i]  = references[i].parameter.empty() ? "NA" : references[i].parameter;
        refCitations[i]   = references[i].citation.empty() ? "NA" : references[i].citation;
        // Handle Date conversion
        struct tm* dt = std::localtime(&references[i].creation_date);
        char buffer[16];
        if (std::strftime(buffer, sizeof(buffer), "%Y-%m-%d", dt)) {
            refCreationDates[i] = buffer;
        } else {
            refCreationDates[i] = "NA";
        }
    }

    return Rcpp::DataFrame::create(
        Rcpp::Named("vendor")          = refVendors,
        Rcpp::Named("name")          = refNames,
        Rcpp::Named("version")       = refVersions,
        Rcpp::Named("usage")         = refUsages,
        Rcpp::Named("note")         = refNotes,
        Rcpp::Named("method_url")        = refMethods,
        Rcpp::Named("documentation_url")           = refUrls,
        Rcpp::Named("parameter")     = refParameters,
        Rcpp::Named("citation")     = refCitations,
        Rcpp::Named("creation_date") = refCreationDates,
        Rcpp::Named("stringsAsFactors")         = false
    );
}
/******************************************************************************/
vector<string> Dataset::getSamples() const {
    return count.getSamples();
}
/******************************************************************************/
Rcpp::DataFrame Dataset::getSampleDistances() const {
    return sampleDists.getSparseDistances(count);
}
/******************************************************************************/
Rcpp::DataFrame Dataset::getSampleTreatmentAssignments() const{
    const map<string, string> sampleToTreatment = count.getSampleTreatmentAssignments();

    if (!sampleToTreatment.empty()) {
        Rcpp::DataFrame df = Rcpp::DataFrame::create(
            Rcpp::Named("sample") = getKeys(sampleToTreatment),
            Rcpp::_["treatment"] = getValues(sampleToTreatment));
        return df;
    }

    return Rcpp::DataFrame::create();
}
/******************************************************************************/
// id, trashCode
const Rcpp::DataFrame Dataset::getScrapReport(string mode) {

    if (mode == "sequence") {
        if (!badAccnos.empty()) {
            const auto uniqueBadSize = static_cast<size_t>(uniqueBad);
            vector<string> badNames(uniqueBadSize, "");
            vector<string> badCodes(uniqueBadSize, "");

            int next = 0;
            for (size_t i = 0; i < trashCodes.size(); i++) {
                if (!trashCodes[i].empty()) {
                    badNames[next] = names[i];
                    // remove last comma
                    trashCodes[i].pop_back();
                    badCodes[next] = trashCodes[i];
                    next++;
                }
            }

            Rcpp::DataFrame df = Rcpp::DataFrame::create(
                Rcpp::Named("sequence_name") = badNames,
                Rcpp::_["trash_code"] = badCodes);
            return df;
        }
    }else {
        if (hasBinTable(mode)) {
            return binTables[getBinTableIndex(mode)].getScrapReport();
        }
    }

    return Rcpp::DataFrame::create();
}
/******************************************************************************/
// type, trashCode, uniqueCount, totalCount
Rcpp::DataFrame Dataset::getScrapSummary() const {

    vector<string> types, codes;
    vector<float> uniqueCounts, totalCounts;

    if (!badAccnos.empty()) {
        types.resize(badAccnos.size());
        codes.resize(badAccnos.size());
        uniqueCounts.resize(badAccnos.size());
        totalCounts.resize(badAccnos.size());

        int index = 0;
        for (auto it = badAccnos.begin(); it != badAccnos.end(); it++) {
            codes[index] = it->first;
            uniqueCounts[index] = it->second[0];
            totalCounts[index] = it->second[1];
            types[index] = "sequence";
            index++;
        }
    }

    if (!binTables.empty()) {
        for (const auto & binTable : binTables) {
            Rcpp::DataFrame df = binTable.getScrapSummary();
            if (df.size() == 4) {
                vector<string> b = Rcpp::as<vector<string>>(df[0]);
                types.insert(types.end(), b.begin(), b.end());

                b = Rcpp::as<vector<string>>(df[1]);
                codes.insert(codes.end(), b.begin(), b.end());

                vector<float> f = Rcpp::as<vector<float>>(df[2]);
                uniqueCounts.insert(uniqueCounts.end(), f.begin(), f.end());

                f = Rcpp::as<vector<float>>(df[3]);
                totalCounts.insert(totalCounts.end(), f.begin(), f.end());
            }
        }
    }

    if (!types.empty()) {
        return Rcpp::DataFrame::create(
            Rcpp::Named("type") = types,
            Rcpp::_["trash_code"] = codes,
            Rcpp::_["unique"] = uniqueCounts,
            Rcpp::_["total"] = totalCounts);
    }

    return Rcpp::DataFrame::create();
}
/******************************************************************************/
// total abundance for each sequence
Rcpp::DataFrame Dataset::getSequenceAbundances(const bool bySample) const{

    if (!bySample) {
        vector<float> abunds = count.getTotalAbundances(getIncludedNamesIndexes());

        Rcpp::DataFrame df = Rcpp::DataFrame::create(
            Rcpp::Named("sequence_name") = select(names, tableSeqs),
            Rcpp::_["abundance"] = abunds);

        return df;
    }

    // ids, abundances, sample(optional), treatment(optional)
    return count.getAbundanceTable(select(names, tableSeqs),
                                    getIncludedNamesIndexes());
}
/******************************************************************************/
vector<vector<float> > Dataset::getSequenceAbundanceBySample(const vector<string>& samples)  const {
    const vector<int> ids = getIncludedNamesIndexes();

    if (samples.empty()) {
        return count.getAbundanceBySample(ids, getSamples());
    }
    return count.getAbundanceBySample(ids, samples);
}
/******************************************************************************/
vector<string> Dataset::getSequences(const string& sample, const bool degap) const {
    vector<string> included;

    if (sample.empty()) {
        if (!degap) {
            for (size_t i = 0; i < tableSeqs.size(); i++) {
                if (tableSeqs[i]) {
                    included.push_back(seqs[i]);
                }
            }
        }else{
            for (size_t i = 0; i < tableSeqs.size(); i++) {
                if (tableSeqs[i]) {
                    included.push_back(degapSeq(seqs[i]));
                }
            }
        }
    }else{
        if (count.hasSample(sample)) {

            if (!degap) {
                // all seqs
                for (size_t i = 0; i < tableSeqs.size(); i++) {
                    // if "good" seq
                    if (tableSeqs[i]) {
                        // if this sequence is in sample
                        if (count.hasSample(sample, i)) {
                            included.push_back(seqs[i]);
                        }
                    }
                }
            }else {
                // all seqs
                for (size_t i = 0; i < tableSeqs.size(); i++) {
                    // if "good" seq
                    if (tableSeqs[i]) {
                        // if this sequence is in sample
                        if (count.hasSample(sample, i)) {
                            included.push_back(degapSeq(seqs[i]));
                        }
                    }
                }
            }
        }
    }

    return included;
}
/******************************************************************************/
vector<vector<string>> Dataset::getSequencesBySample(vector<string> samples,
                                                            const bool degap) const {
    vector<vector<string> > result;

    // return all samples if none specified
    if (samples.empty()) {
        samples = getSamples();
    }

    for (const auto& sample : samples) {
        result.push_back(getSequences(sample, degap));
    }

    return result;
}
/******************************************************************************/
// fasta summary data: starts, ends, lengths, ambigs, polymers, numns
Rcpp::DataFrame Dataset::getSequenceReport() const {

    Rcpp::DataFrame df = Rcpp::DataFrame::create(
        Rcpp::Named("sequence_name") = select(names, tableSeqs),
        Rcpp::_["start"] = select(starts, tableSeqs),
        Rcpp::_["end"] = select(ends, tableSeqs),
        Rcpp::_["length"] = select(lengths, tableSeqs),
        Rcpp::_["ambig"] = select(ambigs, tableSeqs),
        Rcpp::_["longest_homopolymer"] = select(polymers, tableSeqs),
        Rcpp::_["num_n"] = select(numns, tableSeqs));

    return df;
}
/******************************************************************************/
Rcpp::DataFrame Dataset::getSequenceTaxonomyReport() {
    if (hasSequenceTaxonomy){
        return (fillTaxReport("sequence"));
    }
    return Rcpp::DataFrame::create();
}
/******************************************************************************/
vector<string> Dataset::getTreatments() const{
    return count.getTreatments();
}
/******************************************************************************/
double Dataset::getTotal(const vector<string>& samples) const {

    if (samples.empty()) {
        return count.getTotal();
    }else {
       if (hasSequenceData) {

           double seqTotal = 0;

           // all seqs
           for (int i = 0; i < static_cast<int>(tableSeqs.size()); i++) {

               // if "good" seq
               if (tableSeqs[i]) {

                   // include all the requested samples, but may have
                   // additional samples present
                   if (count.hasSamples(samples, i)) {
                       seqTotal += count.getAbundance(i, samples);
                   }
               }
           }

           return seqTotal;
       }
    }

    return 0;
}
/******************************************************************************/
Rcpp::DataFrame Dataset::getTotals(const string& type) const {

    vector<double> totals;
    vector<string> names;

    if (type == "sample") {
        totals = count.getSampleTotals();
        names = getSamples();
    }else if (type == "treatment") {
        totals = count.getTreatmentTotals();
        names = getTreatments();
    }

    if (!totals.empty()) {
        Rcpp::DataFrame df = Rcpp::DataFrame::create(
            Rcpp::Named(type) = names,
            Rcpp::_["abundance"] = totals);
        return df;
    }
    return Rcpp::DataFrame::create();
}
/******************************************************************************/
double Dataset::getUniqueTotal(const vector<string>& samples) const {
    if (samples.empty()) {
        return numUnique;
    }
    return static_cast<double>(getSequenceNames(samples, true).size());
}
/******************************************************************************/
bool Dataset::hasBinTable(const string& type) const {
    return std::any_of(binTables.begin(), binTables.end(), [type](const BinTable& table){
        return table.label == type;
    });
}
/******************************************************************************/
bool Dataset::hasBinTaxonomy(const string& bin_type) const {
    int binTableIndex = getBinTableIndex(bin_type);
    return binTableIndex >= 0 && binTables[binTableIndex].hasBinTaxonomy;
}
/******************************************************************************/
int Dataset::getBinTableIndex(const string& type) const {
    for (int i = 0; i < static_cast<int>(binTables.size()); i++) {
        if (binTables[i].label == type) {
            return i;
        }
    }
    return -1;
}
/******************************************************************************/
bool Dataset::hasSample(const string& sample) const {
    return count.hasSample(sample);
}
/******************************************************************************/
bool Dataset::hasSamples(const vector<string>& samples) const {

    size_t numFound = 0;
    for (const string& sample : samples) {
        if (hasSample(sample)) {
            numFound++;
        }
    }

    return numFound == samples.size();
}
/******************************************************************************/
bool Dataset::hasSeqs() const {
    if (seqs.empty()) {
        return false;
    }

    string id;
    if (allIdentical(seqs, id)) {
        if (id.empty()) { return false; }
    }
    return true;
}
/******************************************************************************/
bool Dataset::isEqual(Dataset& dataset) {

    // sort datasets so we are not considering the order of the data
    sortDataset();
    dataset.sortDataset();

    if (datasetName != dataset.datasetName) {
        string message = "The strollur objects have different dataset names.";
        Rcpp::Rcout << endl << message << endl << endl;
        return false;
    }else if (hasSequenceData != dataset.hasSequenceData) {
        string message = "The strollur objects have different sequence data statuses.";
        Rcpp::Rcout << endl << message << endl << endl;
        return false;
    }else if (hasSequenceTaxonomy != dataset.hasSequenceTaxonomy) {
        string message = "The strollur objects have different classification statuses.";
        Rcpp::Rcout << endl << message << endl << endl;
        return false;
    }else if (!isDoubleEqual(numUnique, dataset.numUnique)) {
        string message = "The strollur objects have different number of unique sequences.";
        Rcpp::Rcout << endl << message << endl << endl;
        return false;
    }else if (names != dataset.names) {
        string message = "The strollur objects include different sequence names.";
        Rcpp::Rcout << endl << message << endl << endl;
        return false;
    }else if (seqs != dataset.seqs) {
        string message = "The strollur objects include different sequence strings.";
        Rcpp::Rcout << endl << message << endl << endl;
        return false;
    }else if (comments != dataset.comments) {
        string message = "The strollur objects include different sequence comments.";
        Rcpp::Rcout << endl << message << endl << endl;
        return false;
    }else if (taxonomies != dataset.taxonomies) {
        string message = "The strollur objects include different sequence taxonomies.";
        Rcpp::Rcout << endl << message << endl << endl;
        return false;
    }else if (alignmentLength != dataset.alignmentLength) {
        string message = "The strollur objects have different alignment lengths.";
        Rcpp::Rcout << endl << message << endl << endl;
        return false;
    }else if (isAligned != dataset.isAligned) {
        string message = "The strollur objects have different alignment statuses.";
        Rcpp::Rcout << endl << message << endl << endl;
        return false;
    }else if (starts != dataset.starts) {
        string message = "The strollur objects include different sequence start values.";
        Rcpp::Rcout << endl << message << endl << endl;
        return false;
    }else if (ends != dataset.ends) {
        string message = "The strollur objects include different sequence end values.";
        Rcpp::Rcout << endl << message << endl << endl;
        return false;
    }else if (lengths != dataset.lengths) {
        string message = "The strollur objects include different sequence lengths.";
        Rcpp::Rcout << endl << message << endl << endl;
        return false;
    }else if (ambigs != dataset.ambigs) {
        string message = "The strollur objects include different sequence ambiguity values.";
        Rcpp::Rcout << endl << message << endl << endl;
        return false;
    }else if (polymers != dataset.polymers) {
        string message = "The strollur objects include different sequence longest homopolymer values.";
        Rcpp::Rcout << endl << message << endl << endl;
        return false;
    }else if (numns != dataset.numns) {
        string message = "The strollur objects include different sequence numn values.";
        Rcpp::Rcout << endl << message << endl << endl;
        return false;
    }else if (tableSeqs != dataset.tableSeqs) {
        string message = "The strollur objects include different sequences.";
        Rcpp::Rcout << endl << message << endl << endl;
        return false;
    }else if (seqIndex != dataset.seqIndex) {
        return false;
    }else if (hasList != dataset.hasList) {
        string message = "The strollur objects include different sequence bin assignment statuses.";
        Rcpp::Rcout << endl << message << endl << endl;
        return false;
    }else if (references != dataset.references) {
        string message = "The strollur objects include different resource_references.";
        Rcpp::Rcout << endl << message << endl << endl;
        return false;
    }else if (count != dataset.count) {
        string message = "The strollur objects include different sequence abundance data.";
        Rcpp::Rcout << endl << message << endl << endl;
        return false;
    }else if (binTables != dataset.binTables) {
        string message = "The strollur objects include different bin data.";
        Rcpp::Rcout << endl << message << endl << endl;
        return false;
    }else if (reports != dataset.reports) {
        string message = "The strollur objects include different report data.";
        Rcpp::Rcout << endl << message << endl << endl;
        return false;
    }else if (trashCodes != dataset.trashCodes) {
        string message = "The strollur objects include different sequence trash codes.";
        Rcpp::Rcout << endl << message << endl << endl;
        return false;
    }else if (!isDoubleEqual(uniqueBad, dataset.uniqueBad)) {
        string message = "The strollur objects include different number of sequences removed.";
        Rcpp::Rcout << endl << message << endl << endl;
        return false;
    }else if (!isMap2FloatingPointVectorEqual(badAccnos,
                                              dataset.badAccnos)) {
        string message = "The strollur objects include different scrap reports.";
        Rcpp::Rcout << endl << message << endl << endl;
        return false;
    }else if (sortNeeded != dataset.sortNeeded) {
        return false;
    }else if (refIndex != dataset.refIndex) {
        return false;
    }

    return true;
}
/******************************************************************************/
void Dataset::mergeSequences(const vector<string>& ids, const string& reason) {
    if (ids.size() != 1) {

        const vector<int> indexes = getIndexes(ids);

        // sanity check: if you have assigned bins, make sure the sequences
        // are in the same bin
        if (!binTables.empty()) {
            // innocent until proven guilty
            vector<bool> okToMerge(binTables.size(), true);

            int tableIndex = 0;
            string message = "Can not merge sequences assigned";
            message += " to different bins.";
            for (const auto& binTable : binTables) {

                // if seqs were assigned to otus
                if (!binTable.okToMerge(indexes)) {
                    okToMerge[tableIndex] = false;
                    message += " The '" + binTable.label + "' bin table has";
                    message += " sequences assigned to different bins.";
                }
                tableIndex++;
            }

            if (!isTrue(okToMerge)) {
                throw Rcpp::exception(message.c_str());
            }
        }

        count.merge(indexes);

        for (size_t i = 1; i < indexes.size(); i++) {
            // no need to update the sample and treatment counts
            removeSequence(indexes[i], reason, false, false);
        }
    }
}
/******************************************************************************/
void Dataset::mergeBins(const vector<string>& ids, const string& reason, const string& type) {
    if (ids.size() != 1) {
        if (hasBinTable(type)) {
            binTables[getBinTableIndex(type)].merge(ids, reason);
        }
    }
}
/******************************************************************************/
void Dataset::removeLineages(const vector<string>& contaminants, const string& trashTag) {
    // if no sequence taxonomy or clusters
    if (!hasSequenceTaxonomy && (binTables.empty())) { return; }

    Utils util;
    vector<vector<string> > conTax(contaminants.size());
    vector<vector<int> > conConfidenceThreshold(contaminants.size());
    vector<bool> conHasConfidences(contaminants.size(), false);

    // split contaminant taxonomies and confidences by level
    for (size_t i = 0; i < contaminants.size(); i++) {

        split(contaminants[i], ';', back_inserter(conTax[i]));
        conConfidenceThreshold[i] = util.removeConfidences(conTax[i]);

        if (sum(conConfidenceThreshold[i]) != 0) {
            conHasConfidences[i] = true;
        }
    }

    if (hasSequenceTaxonomy) {
        // you have sequence taxonomies, remove contaminants
        // and reclassify bins (below)

        // remove seqs assigned to this taxonomy
        for (int i = 0; i < static_cast<int>(taxonomies.size()); i++) {

            if (tableSeqs[i]) {
                vector<string> userTax;
                split(taxonomies[i], ';', back_inserter(userTax));
                const vector<int> userConfidences = util.removeConfidences(userTax);

                // if this seq is a contaminant, remove it
                if (util.searchTax(userTax, userConfidences,
                                   conHasConfidences,
                                   conTax, conConfidenceThreshold)) {
                    removeSequence(i, trashTag, true, true);
                }
            }
        }
    }

    for (auto & binTable : binTables) {

        vector<string> binIds = binTable.getIds(count);
        vector<string> binTaxes;

        // if you have only have bin classifications, and no seq classifications
        if (!hasSequenceTaxonomy) {
            if (binTable.hasBinTaxonomy) {
                binTaxes = binTable.getTaxonomies(binTaxes, count);
            }
        }else{
            binTaxes = binTable.getTaxonomies(taxonomies, count);
        }

        // remove bins assigned to this taxonomy
        for (size_t j = 0; j < binTaxes.size(); j++) {

            vector<string> userTax;
            split(binTaxes[j], ';', back_inserter(userTax));
            const vector<int> userConfidences = util.removeConfidences(userTax);

            // if this seq is a contaminant, remove it
            if (util.searchTax(userTax, userConfidences,
                               conHasConfidences,
                               conTax, conConfidenceThreshold)) {
                vector<string> binToRemove(1, binIds[j]);
                vector<string> trashTags(1, trashTag);

                removeBins(binToRemove, trashTags, binTable.label);
            }
        }
    }

    count.updateTotals();
}
/******************************************************************************/
void Dataset::removeBins(const vector<string>& namesToRemove,
                         const vector<string>& trashTags, const string& type) {

    if (binTables.empty()) { return; }

    if (hasBinTable(type)) {

        if (namesToRemove.size() != trashTags.size()) {
            string message = "Size mismatch. You must provide a trash";
            message += " code for each bin.";
            throw Rcpp::exception(message.c_str());
        }

        for (size_t i = 0; i < namesToRemove.size(); i++) {
            vector<int> seqsToRemove = binTables[getBinTableIndex(type)].remove(namesToRemove[i], trashTags[i]);

            // remove any sequences from removed bin
            for (const int& seq : seqsToRemove) {
                removeSequence(seq, trashTags[i], true, false);
            }

            // remove from other lists
            for (auto & binTable : binTables) {
                if (binTable.label != type) {
                    for (const int& seq : seqsToRemove) {
                        binTable.removeSeq(seq, trashTags[i]);
                    }
                }
            }
        }

        count.updateTotals();
    }
}
/******************************************************************************/
void Dataset::removeSamples(const vector<string>& samples, const string& reason) {
    AbundTable dupCount(count);

    dupCount.removeSamples(samples);

    // // remove samples from count
    // remove any seqs only assigned to these samples
    for (int i = 0; i < static_cast<int>(names.size()); i++) {
        // included seq
        if (tableSeqs[i]) {
            if (sum(dupCount.getAbundances(i)) == 0) {
                removeSequence(i, reason, true, false);

                // remove from list otus
                for (auto & binTable : binTables) {
                    binTable.removeSeq(i, reason);
                }
            }
        }
    }

    count.removeSamples(samples);
}
/******************************************************************************/
void Dataset::removeSequence(const int index, const string& reasons,
                             const bool update, const bool removeFromBin) {
    // remove from tableSeqs and add trashCode
    tableSeqs[index] = false;
    trashCodes[index] += reasons + ",";
    numUnique--;

    // remove from counts
    int abund = 1;
    if (update) {
        if ((!binTables.empty()) && removeFromBin) {

            // remove from list otus
            for (auto & binTable : binTables) {
               binTable.removeSeq(index, reasons);
            }
        }

        abund = count.remove(index);
    }else{
        abund = static_cast<int>(count.getAbundance(index));
    }

    // add to badAccnos
    vector<string> theseReasons;
    split(reasons, ',', back_inserter(theseReasons));

    for (const auto & theseReason : theseReasons) {
        auto itBad = badAccnos.find(theseReason);

        if (itBad != badAccnos.end()) {
            // update counts of trashCode
            itBad->second[0]++;
            itBad->second[1] += abund;
        }else{
            // add new trashCode
            vector<double> badAbunds(2, 1);
            badAbunds[1] = abund;
            badAccnos[theseReason] = badAbunds;
        }
    }

    // update uniqueBad
    uniqueBad++;
}
/******************************************************************************/
void Dataset::removeSequences(const vector<string>& namesToRemove,
                              const vector<string>& trashTags){

    if (namesToRemove.size() != trashTags.size()) {
        string message = "Size mismatch. You must provide a trash";
        message += " code for each sequence.";
        throw Rcpp::exception(message.c_str());
    }

    for (size_t i = 0; i < namesToRemove.size(); i++) {
        auto it = seqIndex.find(namesToRemove[i]);

        if (it != seqIndex.end()) {
            const int index = it->second;

            removeSequence(index, trashTags[i], true, true);
        }else{
            string message = namesToRemove[i] + " is not in ";
            message += "your dataset, ignoring.";
            Rcpp::Rcout << endl << message << endl;
        }
    }

    count.updateTotals();
}
/******************************************************************************/
// for datasets without samples
void Dataset::setAbundance(const vector<string>& n, const vector<float>& abunds,
                            const string& reason){

    if (n.size() != abunds.size()) {
        string message = "Size mismatch. ids and sequences must be";
        message += " the same size.";
        throw Rcpp::exception(message.c_str());
    }

    float diff = 0;

    for (size_t i = 0; i < n.size(); i++) {
        auto it = seqIndex.find(n[i]);

        if (it != seqIndex.end()) {
            const int index = it->second;

            if (abunds[i] == 0) {
                removeSequence(index, reason, true, true);
            }else{
                diff += count.setAbundance(index, abunds[i]);
            }

        }else{
            string message = n[i] + " is not in your dataset,";
            message += " ignoring.";
            Rcpp::Rcout << endl << message << endl;
        }
    }

    count.updateTotals();

    if (diff > 0) {
        // may not be removing the whole sequence perhaps just reducing
        auto itBad = badAccnos.find(reason);

        if (itBad != badAccnos.end()) {
            // update counts of trashCode
            itBad->second[1] += diff;
        }else{
            // add new trashCode
            vector<double> badAbunds(2, 0);
            badAbunds[1] = diff;
            badAccnos[reason] = badAbunds;
        }
    }
}
/******************************************************************************/
// for datasets with samples
void Dataset::setAbundances(const vector<string>& n,
                            const vector<vector<float>>& abunds,
                            const string& reason){

    if (n.size() != abunds.size()) {
        string message = "Size mismatch. ids and sequences must be";
        message += " the same size.";
        throw Rcpp::exception(message.c_str());
    }

    float diff = 0;

    for (size_t i = 0; i < n.size(); i++) {
        auto it = seqIndex.find(n[i]);

        if (it != seqIndex.end()) {
            const int index = it->second;

            if (sum(abunds[i]) == 0) {
                removeSequence(index, reason, true, true);
            }else{
                diff += count.setAbundance(index, abunds[i]);
            }

        }else{
            string message = n[i] + " is not in your dataset,";
            message += " ignoring.";
            Rcpp::Rcout << endl << message << endl;
        }
    }

    count.updateTotals();

    if (diff > 0) {
        // may not be removing the whole sequence perhaps just reducing
        auto itBad = badAccnos.find(reason);

        if (itBad != badAccnos.end()) {
            // update counts of trashCode
            itBad->second[1] += diff;
        }else{
            // add new trashCode
            vector<double> badAbunds(2, 0);
            badAbunds[1] = diff;
            badAccnos[reason] = badAbunds;
        }
    }

}
/******************************************************************************/
void Dataset::setSequences(const vector<string>& n, const vector<string>& s,
                           const vector<string> c){
    if (n.size() != s.size()) {
        string message = "Size mismatch. ids and sequences must be";
        message += " the same size.";
        throw Rcpp::exception(message.c_str());
    }

    // remove quality data when new FASTA data is set
    if (!quality_scores.empty()) {
        quality_scores.clear();
    }

    bool hasComments = false;
    if (!c.empty()) {
        if (c.size() != n.size()) {
            string message = "Size mismatch. When providing comments,";
            message += " ids and comments must be the same size.";
            throw Rcpp::exception(message.c_str());
        }
        hasComments = true;
    }

    SeqReport report;

    for (size_t i = 0; i < n.size(); i++) {

        auto it = seqIndex.find(n[i]);

        if (it != seqIndex.end()) {

            const int index = it->second;

            // update sequence
            seqs[index] = s[i];

            // update start, end, numbase, ambig, polymer, numn
            vector<int> reportResults = report.getReport(s[i]);

            starts[index] = reportResults[0];
            ends[index] = reportResults[1];
            lengths[index] = reportResults[2];
            ambigs[index] = reportResults[3];
            polymers[index] = reportResults[4];
            numns[index] = reportResults[5];

            // update comment
            if (hasComments) {
                comments[index] += " " + c[i];
            }

        }else{
            string message = n[i] + " is not in your dataset,";
            message += " ignoring.";
            Rcpp::Rcout << endl << message << endl;
        }
    }

    // set isAligned and aligned length
    getAlignedLength();
}
/******************************************************************************/
void Dataset::sortDataset() {
    if (!sortNeeded) return;
    const unsigned namesSize = names.size();
    vector<orderAlpha> sortedVector(namesSize);

    for (unsigned i = 0; i < namesSize; i++) {
        sortedVector[i].index = i;
        sortedVector[i].name = names[i];
    }

    sort(sortedVector.begin(), sortedVector.end(), compareAlpha);

    // names, seqIndex
    std::vector<unsigned> order(namesSize, 0);
    for (int i = 0; i < static_cast<int>(sortedVector.size()); i++) {
        order[i] = sortedVector[i].index;
        names[i] = sortedVector[i].name;
        seqIndex[sortedVector[i].name] = i;
    }

    // apply ordered to tableSeqs, seqs, comments, trashCodes, quality_scores
    // starts, ends, lengths, ambigs, polymers, numns,
    applyOrder(tableSeqs, order);
    applyOrder(seqs, order);
    applyOrder(comments, order);
    applyOrder(trashCodes, order);
    applyOrder(starts, order);
    applyOrder(ends, order);
    applyOrder(lengths, order);
    applyOrder(ambigs, order);
    applyOrder(polymers, order);
    applyOrder(numns, order);
    applyOrder(quality_scores, order);

    // taxonomies
    if (hasSequenceTaxonomy) {
        applyOrder(taxonomies, order);
    }
    count.sortAlpha(order);

    // sorts by binName
    for (auto & binTable : binTables) {
        binTable.sortAlpha(order);
    }

    // sort references alphabetically
    if (!references.empty()) {
        sortedVector.clear();
        const unsigned referenceSize = references.size();
        sortedVector.resize(referenceSize);
        for (unsigned i = 0; i < referenceSize; i++) {
            sortedVector[i].index = i;
            sortedVector[i].name = references[i].name;
        }

        sort(sortedVector.begin(), sortedVector.end(), compareAlpha);

        // references, refIndex
        std::vector<unsigned> order(referenceSize, 0);
        for (int i = 0; i < static_cast<int>(sortedVector.size()); i++) {
            order[i] = sortedVector[i].index;
            refIndex[sortedVector[i].name] = i;
        }
        applyOrder(references, order);
    }

    // sort reports by sequence name column
    for (auto & report : reports) {
        report.second.sortAlpha();
    }
    sortNeeded = false;
}
/******************************************************************************/
const Rcpp::RawVector Dataset::serializeDataset() {
    // before we serialize, we must sort.
    // Without sorting, bins and sequences added in different orders will
    // create serialized raw data vectors that could contain the same data and
    // yet is_equal will see them as different.

    sortDataset();

    // Note: reports is sorted as its a map, metadata does not require sorting

    std::stringstream ss; // Use stringstream for in-memory serialization
    {
        cereal::BinaryOutputArchive oarchive(ss);
        oarchive(*this);
    }

    // Convert stringstream content to Rcpp::RawVector
    std::string serialized_data = ss.str();
    Rcpp::RawVector retval(serialized_data.size());
    std::copy(serialized_data.begin(), serialized_data.end(), retval.begin());
    return retval;
}
/******************************************************************************/


