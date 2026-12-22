class DataManager {
    constructor() {
        this.geneEligibilityMap = new Map();
        this.proteinData = [];
        this.uniqueProteins = {};
        this.removalAssessmentMap = new Map();
    }

    /**
     * Load and parse CSV data for gene eligibility
     */
    async loadGeneEligibilityData() {
        try {
            const response = await fetch('DCRT_Gene_list_July_2025.csv');
            if (!response.ok) {
                throw new Error(`Failed to fetch CSV: ${response.status}`);
            }
            
            const csvText = await response.text();
            this.parseGeneEligibilityCSV(csvText);
            
            console.log(`Loaded eligibility data for ${this.geneEligibilityMap.size} genes`);
        } catch (error) {
            console.error('Error loading gene eligibility data:', error);
            throw error;
        }
    }

    /**
     * Parse CSV text and populate gene eligibility map
     */
    parseGeneEligibilityCSV(csvText) {
        const lines = csvText.split('\n');
        const headers = lines[0].split('\t');
        
        const entityNameIndex = headers.findIndex(h => h.trim() === 'Entity Name');
        const eligibilityIndex = headers.findIndex(h => h.trim() === 'Eligibility');
        
        if (entityNameIndex === -1 || eligibilityIndex === -1) {
            console.warn('Required columns not found in CSV');
            return;
        }
        
        for (let i = 1; i < lines.length; i++) {
            const columns = lines[i].split('\t');
            if (columns.length > Math.max(entityNameIndex, eligibilityIndex)) {
                const geneName = columns[entityNameIndex]?.trim();
                const eligibility = columns[eligibilityIndex]?.trim();
                
                if (geneName && eligibility) {
                    this.geneEligibilityMap.set(geneName, eligibility);
                }
            }
        }
    }

    /**
     * Get eligibility status for a gene
     */
    getGeneEligibility(geneName) {
        return this.geneEligibilityMap.get(geneName) || 'N/A';
    }
    
    async loadRemovalAssessment() {
        try {
            const response = await fetch('repeat_type_assessment.csv');
            if (!response.ok) {
                throw new Error(`Failed to fetch assessment: ${response.status}`);
            }
            const text = await response.text();
            text.split(/\r?\n/).slice(1).forEach(line => {
                const i = line.lastIndexOf(',');
                if (i < 0) return;
                const type = line.slice(0, i).replace(/^"|"$/g, '').trim();
                const label = line.slice(i + 1).trim();
                if (type && label) this.removalAssessmentMap.set(type, label);
            });
        } catch (error) {
            console.warn('Removal assessment not loaded:', error);
        }
    }

    getRemovalAssessment(repeatType) {
        if (!this.removalAssessmentMap.size) return '';
        return this.removalAssessmentMap.get(repeatType) || 'Unclear';
    }

    buildRepeatTypeDetails(repeatTypeCounts) {
        return Object.entries(repeatTypeCounts || {})
            .sort((a, b) => b[1] - a[1] || a[0].localeCompare(b[0]))
            .map(([type, count]) => ({ type, count, assessment: this.getRemovalAssessment(type) }));
    }

    /**
     * Load protein data from JSON
     */
    async loadProteinData() {
        try {
            await this.loadRemovalAssessment();
            const response = await fetch('./all_annotated_repeats.json');
            if (!response.ok) {
                throw new Error(`Network response was not ok: ${response.status}`);
            }
            
            const data = await response.json();
            console.log(`Data loaded successfully: ${data.length} records found`);
            
            this.proteinData = data;
            this.processProteinData();
            
            return this.getUniqueProteinsArray();
        } catch (error) {
            console.error('Error loading protein data:', error);
            throw error;
        }
    }

    /**
     * Process raw protein data into unique proteins with metadata
     */
    processProteinData() {
        const uniqueProteins = {};
        
        this.proteinData.forEach(item => {
            const uniqueKey = item.uniProtId;
            const aliases = this.extractAliases(item);
            const proteinMetadata = this.createProteinMetadata(item, aliases);
            
          if (!uniqueProteins[uniqueKey]) {
            const initialRepeatType = item.repeatType || 'Unknown';
            uniqueProteins[uniqueKey] = {
                ...proteinMetadata,
                repeats: [item],
                repeatCount: 1,
                repeatTypeCounts: {
                    [initialRepeatType]: 1
                },
                eligibility: this.getGeneEligibility(item.geneName || 'Unknown')
            };
        }else {
                this.mergeProteinData(uniqueProteins[uniqueKey], item, aliases);
            }
        });
        
             // Calculate exon-level properties across all repeats for each protein
        Object.values(uniqueProteins).forEach(protein => {
            protein.hasSingleRepeatExon = this.checkHasSingleRepeatExon(protein.repeats);
            protein.exonRecords = this.buildPrimaryExonRecords(protein.repeats);
            protein.repeatTypeDetails = this.buildRepeatTypeDetails(protein.repeatTypeCounts);
        });
        
        this.uniqueProteins = uniqueProteins;
        }

        /**
         * Extract aliases from protein item
         */

    extractAliases(item) {
        const aliases = new Set();
        
        if (item.aliases) {
            if (typeof item.aliases === 'string') {
                item.aliases.split(',').forEach(alias => {
                    const trimmed = alias.trim();
                    if (trimmed) aliases.add(trimmed);
                });
            } else if (Array.isArray(item.aliases)) {
                item.aliases.forEach(alias => {
                    if (alias && alias.trim()) aliases.add(alias.trim());
                });
            }
        }
        
        return Array.from(aliases).filter(a => a && a !== 'Unknown');
    }

   /**
 * Create protein metadata object
 */
        createProteinMetadata(item, aliases) {
            const hasInFrameExons = this.checkInFrameExons(item);
            const hasFullyCodingExons = this.checkFullyCodingExons(item);
            const spansExons = item.blockCount > 1;
            const nonSpanningRepeat = item.blockCount === 1;
            const hasNonSpanningInFrameRepeats = this.checkNonSpanningInFrameRepeats(item);
        
            return {
                gene: item.geneName || 'Unknown',
                aliases: aliases,
                aliasString: aliases.length > 0 ? aliases.join(', ') : '',
                searchableText: this.createSearchableText(item, aliases),
                uniprotId: item.uniProtId || 'Unknown',
                repeatType: item.repeatType || 'Unknown',
                status: item.status || 'Unknown',
                chromosome: item.chrom || 'Unknown',
                hasInFrameExons: hasInFrameExons,
                hasFullyCodingExons: hasFullyCodingExons,
                hasSpanningExons: spansExons,
                hasNonSpanningRepeats: nonSpanningRepeat,
                hasNonSpanningInFrameRepeats: hasNonSpanningInFrameRepeats
            };
        }

    /**
     * in_frame / out_of_frame only apply to exons with coding sequence on both sides. Exons that
     * contain the start or the end of the coding sequence get their own label, because skipping
     * them would remove the start or stop codon.
     */
    resolveFrameStatus(exon) {
        if (exon.coding_status === 'non_coding') return 'non_coding';
        const utr = exon.utr_status || '';
        const has5 = utr.includes("5'");
        const has3 = utr.includes("3'");
        if (has5 && has3) return 'start_and_stop_codon';
        if (has5) return 'start_codon';
        if (has3) return 'stop_codon';
        const ps = exon.protein_start;
        const startsProtein = ps === 1 || (Array.isArray(ps) && ps.includes(1));
        if (exon.coding_status === 'fully_coding' && startsProtein) return 'start_codon';
        return exon.frame_status;
    }

    /**
     * For each exon of the protein's primary transcript (the one shown on the entry page and used
     * for the stars: first canonical transcript, otherwise the first transcript), record whether the
     * exon is in frame, fully coding, contains only non-spanning repeats, and contains exactly one
     * repeat. The exon criteria on the start page are applied to these records, so that ticked
     * criteria must all be met by the same exon, as for the stars on the entry pages.
     */
    buildPrimaryExonRecords(repeats) {
        const sorted = [...repeats].sort((a, b) => (a.protein_start || 0) - (b.protein_start || 0));
        const transcriptsOf = item => (item.ensembl_exon_info && item.ensembl_exon_info.transcripts) || [];
        let chosen = null;
        for (const item of sorted) {
            const canonical = transcriptsOf(item).find(t => t.is_canonical);
            if (canonical) { chosen = canonical.transcript_id; break; }
        }
        if (!chosen) {
            for (const item of sorted) {
                const transcripts = transcriptsOf(item);
                if (transcripts.length) { chosen = transcripts[0].transcript_id; break; }
            }
        }
        if (!chosen) return [];

        const exons = new Map();
        repeats.forEach(item => {
            const transcript = transcriptsOf(item).find(t => t.transcript_id === chosen);
            if (!transcript || !transcript.containing_exons) return;
            transcript.containing_exons.forEach(exon => {
                let record = exons.get(exon.exon_id);
                if (!record) {
                    record = {
                        inFrame: this.resolveFrameStatus(exon) === 'in_frame',
                        fullyCoding: exon.coding_status === 'fully_coding',
                        hasSpanning: false,
                        repeatKeys: new Set()
                    };
                    exons.set(exon.exon_id, record);
                }
                record.repeatKeys.add(`${item.protein_start}-${item.protein_end}`);
                if (item.blockCount > 1) record.hasSpanning = true;
            });
        });
        return Array.from(exons.values()).map(r => ({
            inFrame: r.inFrame,
            fullyCoding: r.fullyCoding,
            nonSpanning: !r.hasSpanning,
            singleRepeat: r.repeatKeys.size === 1
        }));
    }

    /**
     * Check if protein has in-frame exons
     */
    checkInFrameExons(item) {
        return item.ensembl_exon_info && 
               item.ensembl_exon_info.transcripts && 
               item.ensembl_exon_info.transcripts.some(t => 
                   t.containing_exons && 
                   t.containing_exons.some(e => 
                       this.resolveFrameStatus(e) === 'in_frame'
                   )
               );
    }

    /**
     * Check if protein has fully coding exons
     */
    checkFullyCodingExons(item) {
        return item.ensembl_exon_info &&
               item.ensembl_exon_info.transcripts &&
               item.ensembl_exon_info.transcripts.some(t =>
                   t.containing_exons &&
                   t.containing_exons.some(e =>
                       e.coding_status === 'fully_coding'
                   )
               );
    }
    /**
     * Check if protein has non-spanning repeats within in-frame AND fully coding exons
     */
    checkNonSpanningInFrameRepeats(item) {
        // First check if the repeat itself is non-spanning (blockCount = 1)
        if (!item.blockCount || item.blockCount !== 1) {
            return false;
        }
        
        // Then check if it has exon info and is within in-frame AND fully coding exons
        return item.ensembl_exon_info && 
               item.ensembl_exon_info.transcripts && 
               item.ensembl_exon_info.transcripts.some(t => 
                   t.containing_exons && 
                   t.containing_exons.some(e => 
                       this.resolveFrameStatus(e) === 'in_frame' && 
                       e.coding_status === 'fully_coding'
                   )
               );
    }

    /**
     * Check if protein has at least one "perfect target exon" that meets all 4 criteria:
     * 1. In-frame (reading frame aligns with CDS)
     * 2. Fully coding (entire exon is within CDS boundaries) 
     * 3. Contains at least one repeat with blockCount=1 (non-spanning repeat)
     * 4. Does NOT contain any repeat with blockCount>1 (no spanning repeats in that exon)
     */
    checkHasPerfectTargetExon(allRepeats) {
        // Build a map of exon_id -> repeats in that exon
        const exonToRepeats = new Map();
        
        allRepeats.forEach(repeat => {
            if (repeat.ensembl_exon_info && repeat.ensembl_exon_info.transcripts) {
                repeat.ensembl_exon_info.transcripts.forEach(transcript => {
                    if (transcript.containing_exons) {
                        transcript.containing_exons.forEach(exon => {
                            const exonKey = `${transcript.transcript_id}_${exon.exon_id}`;
                            if (!exonToRepeats.has(exonKey)) {
                                exonToRepeats.set(exonKey, {
                                    exonInfo: exon,
                                    repeats: []
                                });
                            }
                            exonToRepeats.get(exonKey).repeats.push(repeat);
                        });
                    }
                });
            }
        });
        
        // Check each exon to see if it meets all 4 criteria
        for (const [exonKey, exonData] of exonToRepeats) {
            const exon = exonData.exonInfo;
            const repeatsInExon = exonData.repeats;
            
            // Criteria 1 & 2: Must be in-frame AND fully coding
            if (this.resolveFrameStatus(exon) !== 'in_frame' || exon.coding_status !== 'fully_coding') {
                continue;
            }
            
            // Criteria 3: Must contain at least one repeat with blockCount=1
            const hasNonSpanningRepeat = repeatsInExon.some(r => r.blockCount === 1);
            if (!hasNonSpanningRepeat) {
                continue;
            }
            
            // Criteria 4: Must NOT contain any repeat with blockCount>1
            const hasSpanningRepeat = repeatsInExon.some(r => r.blockCount > 1);
            if (hasSpanningRepeat) {
                continue;
            }
            
            // If we get here, this exon meets all 4 criteria!
            return true;
        }
        
        return false;
    }


            /**
         * Check if protein has at least one exon containing exactly one repeat
         */
        checkHasSingleRepeatExon(allRepeats) {
            const exonToRepeats = new Map();
        
            allRepeats.forEach(repeat => {
                if (repeat.ensembl_exon_info && repeat.ensembl_exon_info.transcripts) {
                    repeat.ensembl_exon_info.transcripts.forEach(transcript => {
                        if (transcript.containing_exons) {
                            transcript.containing_exons.forEach(exon => {
                                const exonKey = `${transcript.transcript_id}_${exon.exon_id}`;
        
                                if (!exonToRepeats.has(exonKey)) {
                                    exonToRepeats.set(exonKey, []);
                                }
        
                                exonToRepeats.get(exonKey).push(repeat);
                            });
                        }
                    });
                }
            });
        
            return Array.from(exonToRepeats.values()).some(
                repeatsInExon => repeatsInExon.length === 1
            );
        }
    /**
     * Create searchable text for protein
     */
    createSearchableText(item, aliases) {
        return [
            item.geneName || '',
            item.uniProtId || '',
            ...aliases
        ].join(' ').toLowerCase();
    }

    /**
     * Merge additional protein data into existing entry
     */
    mergeProteinData(existingProtein, newItem, newAliases) {
        const repeatType = newItem.repeatType || 'Unknown';

        existingProtein.repeats.push(newItem);
        existingProtein.repeatCount++;
        
        existingProtein.repeatTypeCounts = existingProtein.repeatTypeCounts || {};
        existingProtein.repeatTypeCounts[repeatType] = (existingProtein.repeatTypeCounts[repeatType] || 0) + 1;

        existingProtein.repeatType = Object.keys(existingProtein.repeatTypeCounts)
            .sort()
            .join(' / ');
        
        // Merge aliases
        const existingAliases = new Set(existingProtein.aliases);
        newAliases.forEach(alias => existingAliases.add(alias));
        existingProtein.aliases = Array.from(existingAliases);
        existingProtein.aliasString = Array.from(existingAliases).length > 0 ? 
            Array.from(existingAliases).join(', ') : '';
        existingProtein.searchableText = this.createSearchableText(
            { geneName: existingProtein.gene, uniProtId: existingProtein.uniprotId },
            Array.from(existingAliases)
        );
        
        // Update properties if found
        if (this.checkInFrameExons(newItem)) {
            existingProtein.hasInFrameExons = true;
        }
        if (this.checkFullyCodingExons(newItem)) {
            existingProtein.hasFullyCodingExons = true;
        }
        if (newItem.blockCount > 1) {
            existingProtein.hasSpanningExons = true;
        }
        if (newItem.blockCount === 1) {
            existingProtein.hasNonSpanningRepeats = true;
        }
        if (this.checkNonSpanningInFrameRepeats(newItem)) {
            existingProtein.hasNonSpanningInFrameRepeats = true;
        }
    }

    /**
     * Get unique proteins as array
     */
    getUniqueProteinsArray() {
        return Object.values(this.uniqueProteins);
    }

    /**
     * Get unique values for filters
     */
    getFilterOptions() {
        const repeatTypes = new Set();
        const statuses = new Set();
        const eligibilityValues = new Set();
        
        this.proteinData.forEach(item => {
            repeatTypes.add(item.repeatType || 'Unknown');
            statuses.add(item.status || 'Unknown');
        });
        
        this.getUniqueProteinsArray().forEach(protein => {
            eligibilityValues.add(protein.eligibility);
        });
        
        return {
            repeatTypes: Array.from(repeatTypes).sort(),
            statuses: Array.from(statuses),
            eligibilityValues: Array.from(eligibilityValues).sort((a, b) => {
                if (a === 'N/A') return 1;
                if (b === 'N/A') return -1;
                return a.localeCompare(b);
            })
        };
    }
}
