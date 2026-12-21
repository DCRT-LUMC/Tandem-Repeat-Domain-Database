export class DataProcessor {
    constructor() {
        this.originalRepeatRegions = [];
        this.processedRepeatRegions = [];
        this.processedExonData = null;
        this.assessmentMap = new Map();
    }

    async fetchProteinData(uniprotId, dataUrl) {
        try {
            const response = await fetch(dataUrl);
            const data = await response.json();
            
            const proteinRepeats = data.filter(item => item.uniProtId === uniprotId);
            
            if (!proteinRepeats.length) {
                throw new Error(`No data found for protein ${uniprotId}`);
            }
            
            await this.loadAssessmentMap();
            this.originalRepeatRegions = proteinRepeats;
            return this.processProteinData(proteinRepeats);
        } catch (error) {
            console.error('Error loading data:', error);
            throw error;
        }
    }

    async loadAssessmentMap() {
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
                if (type && label) this.assessmentMap.set(type, label);
            });
        } catch (error) {
            console.warn('Repeat type assessment not loaded:', error);
        }
    }

    processProteinData(repeats) {
        try {
            // Sort repeats by position
            repeats.sort((a, b) => {
                const getStart = r => r.protein_start || 
                    (r.position && r.position.match(/amino acids (\d+)-(\d+)/) ? 
                     parseInt(r.position.match(/amino acids (\d+)-(\d+)/)[1]) : 0);
                
                return getStart(a) - getStart(b);
            });
            
            const repeatTypesPresent = [...new Set(repeats.map(r => r.repeatType).filter(Boolean))];

            const repeatTypeCounts = repeats.reduce((acc, repeat) => {
                const type = repeat.repeatType || 'Unknown';
                acc[type] = (acc[type] || 0) + 1;
                return acc;
            }, {});
            
            const repeatTypeSummary = repeatTypesPresent.length > 0
                ? repeatTypesPresent.join(' / ')
                : 'Unknown';
            
            const proteinInfo = {
                uniProtId: repeats[0].uniProtId,
                canonicalUniProtId: repeats[0].canonicalUniProtId || repeats[0].uniProtId || 'Unknown',
                uniProtDescription: repeats[0].uniProtDescription || 'Unknown',
                geneName: repeats[0].geneName || 'Unknown',
                repeatType: repeatTypeSummary,
                repeatTypesPresent: repeatTypesPresent,
                repeatTypeCounts: repeatTypeCounts,
                status: repeats[0].status || 'Unknown',
                chrom: repeats[0].chrom || 'Unknown',
                strand: repeats[0].strand || 'Unknown',
                aliases: repeats[0].aliases || []
            };
            proteinInfo.repeatTypeDetails = Object.entries(repeatTypeCounts)
                .sort((a, b) => b[1] - a[1] || a[0].localeCompare(b[0]))
                .map(([type, count]) => ({
                    type,
                    count,
                    assessment: this.assessmentMap.size ? (this.assessmentMap.get(type) || 'Unclear') : ''
                }));
            // Extract genomic range
            if (repeats.length > 0) {
                const chromStarts = repeats.map(r => r.chromStart).filter(s => s !== undefined);
                const chromEnds = repeats.map(r => r.chromEnd).filter(e => e !== undefined);
                
                if (chromStarts.length > 0 && chromEnds.length > 0) {
                    const minStart = Math.min(...chromStarts);
                    const maxEnd = Math.max(...chromEnds);
                    proteinInfo.genomicRange = `${minStart}-${maxEnd}`;
                }
            }
            
            // Process repeat regions
            const repeatRegions = this.extractRepeatRegions(repeats);
            this.processedRepeatRegions = repeatRegions;
            
            // Process exon data
            const exonData = this.extractExonData(repeatRegions);
            if (exonData) {
                this.processedExonData = exonData;
            }
            
            return { proteinInfo, repeatRegions, exonData };
        } catch (error) {
            console.error("Error processing protein data:", error);
            throw error;
        }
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

    extractRepeatRegions(repeats) {
    const repeatRegions = [];
    const colorOptions = ["#ff5f5f", "#5fba7d", "#5f87ff", "#ffaf5f", "#bf5fff", "#dc3545", "#fd7e14", "#ffc107", "#20c997", "#0dcaf0"];
    const typeCounters = {};

    repeats.forEach((repeat, index) => {
        const start = repeat.protein_start;
        const end = repeat.protein_end;
        const repeatType = repeat.repeatType || 'Unknown';

        typeCounters[repeatType] = (typeCounters[repeatType] || 0) + 1;
        const label = `${repeatType}${typeCounters[repeatType]}`;

        if (start && end) {
            const length = end - start + 1;
            const color = colorOptions[index % colorOptions.length];
            const colorHex = color.replace("#", "0x");

            repeatRegions.push({
                start,
                end,
                length,
                color,
                colorHex,
                position: repeat.position,
                ensembl_exon_info: repeat.ensembl_exon_info,
                chromStart: repeat.chromStart,
                chromEnd: repeat.chromEnd,
                blockSizes: repeat.blockSizes,
                chromStarts: repeat.chromStarts,
                repeatType: repeatType,
                blockCount: repeat.blockCount,
                label: label,
                assessment: this.assessmentMap.size ? (this.assessmentMap.get(repeatType) || 'Unclear') : ''
            });
        } else {
            const posMatch = repeat.position && repeat.position.match(/amino acids (\d+)-(\d+)/);
            if (posMatch) {
                const start = parseInt(posMatch[1]);
                const end = parseInt(posMatch[2]);
                const length = end - start + 1;
                const color = colorOptions[index % colorOptions.length];
                const colorHex = color.replace("#", "0x");

                repeatRegions.push({
                    start,
                    end,
                    length,
                    color,
                    colorHex,
                    position: repeat.position,
                    ensembl_exon_info: repeat.ensembl_exon_info,
                    chromStart: repeat.chromStart,
                    chromEnd: repeat.chromEnd,
                    blockSizes: repeat.blockSizes,
                    chromStarts: repeat.chromStarts,
                    repeatType: repeatType,
                    blockCount: repeat.blockCount,
                    label: label,
                    assessment: this.assessmentMap.size ? (this.assessmentMap.get(repeatType) || 'Unclear') : ''
                });
            }
        }
    });

    return repeatRegions;
    }

    extractExonData(repeatRegions) {
        const exonData = { transcript: null, exons: [] };
        let hasExonData = false;
        
        // Check for exon data
        for (const repeat of repeatRegions) {
            if (repeat.ensembl_exon_info && repeat.ensembl_exon_info.transcripts && 
                repeat.ensembl_exon_info.transcripts.length > 0) {
                hasExonData = true;
                break;
            }
        }
        
        if (!hasExonData) {
            return null;
        }
        
        // Find canonical transcript
        for (const repeat of repeatRegions) {
            if (!repeat.ensembl_exon_info || !repeat.ensembl_exon_info.transcripts) continue;
            
            const canonical = repeat.ensembl_exon_info.transcripts.find(t => t.is_canonical);
            if (canonical) {
                exonData.transcript = canonical;
                break;
            }
        }
        
        // If no canonical found, use first transcript
        if (!exonData.transcript) {
            for (const repeat of repeatRegions) {
                if (repeat.ensembl_exon_info && repeat.ensembl_exon_info.transcripts && 
                    repeat.ensembl_exon_info.transcripts.length > 0) {
                    exonData.transcript = repeat.ensembl_exon_info.transcripts[0];
                    break;
                }
            }
        }
        
        if (!exonData.transcript) {
            return null;
        }
        
        // Collect exons
        const transcriptId = exonData.transcript.transcript_id;
        const exonMap = new Map();
        
        for (const repeat of repeatRegions) {
            if (!repeat.ensembl_exon_info || !repeat.ensembl_exon_info.transcripts) continue;
            
            const transcript = repeat.ensembl_exon_info.transcripts.find(t => t.transcript_id === transcriptId);
            if (!transcript || !transcript.containing_exons) continue;
            
            const repeatStart = repeat.protein_start || (repeat.position && repeat.position.match(/amino acids (\d+)-(\d+)/) ? parseInt(repeat.position.match(/amino acids (\d+)-(\d+)/)[1]) : null);
            const repeatEnd = repeat.protein_end || (repeat.position && repeat.position.match(/amino acids (\d+)-(\d+)/) ? parseInt(repeat.position.match(/amino acids (\d+)-(\d+)/)[2]) : null);
            
            if (!repeatStart || !repeatEnd) continue;
            
            const repeatLabel = repeat.label || `${repeat.repeatType || 'Unknown'}1`;
            const hasBlockCount1 = repeat.blockCount === 1;
            
            for (const exon of transcript.containing_exons) {
                const exonKey = exon.exon_id;
                
                if (!exonMap.has(exonKey)) {
                    exonMap.set(exonKey, {
                        exon_number: exon.exon_number,
                        exon_id: exon.exon_id,
                        position: exon.position,
                        coding_status: exon.coding_status || 'Unknown',
                        frame_status: this.resolveFrameStatus(exon) || 'Unknown',
                        start_phase: exon.phase !== undefined ? exon.phase : 'Unknown',
                        end_phase: exon.end_phase !== undefined ? exon.end_phase : 'Unknown',
                        repeat_regions: [{
                            label: repeatLabel,
                            repeatType: repeat.repeatType || 'Unknown',
                            start: repeatStart,
                            end: repeatEnd,
                            blockCount: repeat.blockCount,
                            assessment: repeat.assessment
                        }],
                        repeat_start: exon.protein_start,
                        repeat_end: exon.protein_end,
                        overlap_bp: exon.overlap_bp || 0,
                        overlap_percentage: exon.overlap_percentage,
                        exon_genomic_start: exon.exon_start,
                        exon_genomic_end: exon.exon_end,
                        has_blockcount_1: hasBlockCount1,
                        has_higher_blockcount: repeat.blockCount > 1
                    });
                } else {
                    const existingExon = exonMap.get(exonKey);
                    const hasRepeat = existingExon.repeat_regions.some(r => 
                        r.start === repeatStart && r.end === repeatEnd);
                    
                    if (!hasRepeat) {
                     existingExon.repeat_regions.push({
                            label: repeatLabel,
                            repeatType: repeat.repeatType || 'Unknown',
                            start: repeatStart,
                            end: repeatEnd,
                            blockCount: repeat.blockCount,
                            assessment: repeat.assessment
                        });
                        
                        if (hasBlockCount1) {
                            existingExon.has_blockcount_1 = true;
                        }
                        
                        if (repeat.blockCount > 1) {
                            existingExon.has_higher_blockcount = true;
                        }
                        existingExon.overlap_bp += (exon.overlap_bp || 0);
                        exonMap.set(exonKey, existingExon);
                    }
                }
            }
        }
        
                // Recalculate overlap %: union of all repeat blocks inside each exon, divided by exon length (end - start + 1)
                const toNumList = v => Array.isArray(v) ? v.map(Number) : String(v).split(',').filter(s => s !== '').map(Number);
                const intervalsByExon = new Map();
                for (const repeat of repeatRegions) {
                    const tr = repeat.ensembl_exon_info && repeat.ensembl_exon_info.transcripts
                        ? repeat.ensembl_exon_info.transcripts.find(t => t.transcript_id === transcriptId) : null;
                    if (!tr || !tr.containing_exons) continue;
                    const sizes = toNumList(repeat.blockSizes);
                    const starts = toNumList(repeat.chromStarts);
                    if (starts.length && sizes.length &&
                        repeat.chromStart + starts[starts.length - 1] + sizes[sizes.length - 1] !== repeat.chromEnd) {
                        starts[starts.length - 1] = repeat.chromEnd - repeat.chromStart - sizes[sizes.length - 1];
                    }
                    for (const exon of tr.containing_exons) {
                        if (!intervalsByExon.has(exon.exon_id)) intervalsByExon.set(exon.exon_id, []);
                        for (let i = 0; i < sizes.length; i++) {
                            const s = Math.max(repeat.chromStart + starts[i] + 1, exon.exon_start);
                            const e = Math.min(repeat.chromStart + starts[i] + sizes[i], exon.exon_end);
                            if (e >= s) intervalsByExon.get(exon.exon_id).push([s, e]);
                        }
                    }
                }
                exonMap.forEach(ex => {
                    const iv = (intervalsByExon.get(ex.exon_id) || []).sort((a, b) => a[0] - b[0]);
                    let covered = 0, curS = null, curE = null;
                    for (const [s, e] of iv) {
                        if (curE === null || s > curE + 1) {
                            if (curE !== null) covered += curE - curS + 1;
                            curS = s; curE = e;
                        } else if (e > curE) {
                            curE = e;
                        }
                    }
                    if (curE !== null) covered += curE - curS + 1;
                    const exonLength = ex.exon_genomic_end - ex.exon_genomic_start + 1;
                    if (exonLength > 0) {
                        ex.overlap_percentage = Math.min(100, Math.round((covered / exonLength) * 10000) / 100);
                    }
                });
                
        exonData.exons = Array.from(exonMap.values()).sort((a, b) => a.exon_number - b.exon_number);
        
        return exonData.exons.length > 0 ? exonData : null;
    }

    getProcessedRepeatRegions() {
        return this.processedRepeatRegions;
    }

    getProcessedExonData() {
        return this.processedExonData;
    }

    getOriginalRepeatRegions() {
        return this.originalRepeatRegions;
    }
}
