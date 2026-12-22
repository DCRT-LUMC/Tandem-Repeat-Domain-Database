class FilterManager {
    constructor(table, tableData) {
        this.table = table;
        this.tableData = tableData;
        this.customFilters = new Map();
    }

    /**
     * Initialize all filter controls
     */
    initializeFilters() {
        this.setupRepeatTypeFilter();
        this.setupStatusFilter();
        this.setupEligibilityFilter();
        this.setupRepeatCountFilter();
        this.setupExonCriteriaFilter();
        this.setupPotentiallyRemovableFilter();
        this.setupResetButton();
    }

    /**
     * Setup repeat type filter
     */
    setupRepeatTypeFilter() {
        $('#repeatTypeFilter').on('change', (event) => {
            const value = event.target.value;
            this.table.column(4).search(value).draw();
        });
    }

    /**
     * Setup status filter
     */
    setupStatusFilter() {
        $('#statusFilter').on('change', (event) => {
            const value = event.target.value;
            
            this.removeCustomFilter('statusFilter');
            
            if (value) {
                const statusFilter = (settings, searchData, index, rowData, counter) => {
                    const status = rowData.status ? rowData.status.toLowerCase() : '';
                    
                    if (value === 'reviewed') {
                        return status.includes('reviewed') && !status.includes('unreviewed');
                    } else if (value === 'unreviewed') {
                        return status.includes('unreviewed');
                    }
                    
                    return true;
                };
                
                this.addCustomFilter('statusFilter', statusFilter);
            }
            
            this.table.draw();
        });
    }

    /**
     * Setup eligibility filter
     */
    setupEligibilityFilter() {
        $('#eligibilityFilter').on('change', (event) => {
            const value = event.target.value;
            this.table.column(7).search(value).draw();
        });
    }

    /**
 * Setup repeat count filter
 */
        setupRepeatCountFilter() {
            $('#repeatCountValue').on('input change', () => {
                this.removeCustomFilter('repeatCountFilter');
        
                const minCount = parseInt($('#repeatCountValue').val(), 10);
        
                if (!Number.isNaN(minCount) && minCount > 0) {
                    const repeatCountFilter = (settings, data, dataIndex, rowData) => {
                        const counts = Object.values(rowData.repeatTypeCounts || {});
                        const maxCount = counts.length > 0 ? Math.max(...counts) : 0;
                        return maxCount >= minCount;
                    };
        
                    this.addCustomFilter('repeatCountFilter', repeatCountFilter);
                }
        
                this.table.draw();
            });
        
            // Trigger once on load so the default value is respected
            $('#repeatCountValue').trigger('change');
        }
    /**
     * Setup the exon criteria (in-frame, non-spanning, fully coding, single repeat).
     * All ticked criteria must be met by the SAME exon of the protein (primary transcript),
     * which is the rule used for the stars on the entry pages and for candidate=true in the API.
     */
    setupExonCriteriaFilter() {
        const boxes = '#inFrameExonCheck, #exonSpanningCheck, #fullyCodingCheck, #singleRepeatCheck';
        $(boxes).on('change', () => {
            this.removeCustomFilter('exonCriteriaFilter');

            const inFrame = $('#inFrameExonCheck').is(':checked');
            const nonSpanning = $('#exonSpanningCheck').is(':checked');
            const fullyCoding = $('#fullyCodingCheck').is(':checked');
            const singleRepeat = $('#singleRepeatCheck').is(':checked');

            if (inFrame || nonSpanning || fullyCoding || singleRepeat) {
                const exonCriteriaFilter = (settings, searchData, index, rowData, counter) => {
                    return (rowData.exonRecords || []).some(exon =>
                        (!inFrame || exon.inFrame) &&
                        (!nonSpanning || exon.nonSpanning) &&
                        (!fullyCoding || exon.fullyCoding) &&
                        (!singleRepeat || exon.singleRepeat)
                    );
                };
                this.addCustomFilter('exonCriteriaFilter', exonCriteriaFilter);
            }

            this.table.draw();
        });
    }

    /**
     * Setup potentially removable repeat type filter:
     * show proteins with at least one repeat type assessed as "Potentially removable"
     */
    setupPotentiallyRemovableFilter() {
        $('#potentiallyRemovableCheck').on('change', (event) => {
            this.removeCustomFilter('potentiallyRemovableFilter');

            if ($(event.target).is(':checked')) {
                const potentiallyRemovableFilter = (settings, searchData, index, rowData, counter) => {
                    return Array.isArray(rowData.repeatTypeDetails) &&
                        rowData.repeatTypeDetails.some(d => d.assessment === 'Potentially removable');
                };

                this.addCustomFilter('potentiallyRemovableFilter', potentiallyRemovableFilter);
            }

            this.table.draw();
        });
    }

    /**
     * Setup reset filters button
     */
    setupResetButton() {
        $('#resetFilters').on('click', () => {
            this.resetAllFilters();
        });
    }

    /**
     * Add a custom filter
     */
    addCustomFilter(name, filterFunction) {
        filterFunction.filterName = name;
        this.customFilters.set(name, filterFunction);
        $.fn.dataTable.ext.search.push(filterFunction);
    }

    /**
     * Remove a custom filter
     */
    removeCustomFilter(name) {
        if (this.customFilters.has(name)) {
            const filterFunction = this.customFilters.get(name);
            $.fn.dataTable.ext.search = $.fn.dataTable.ext.search.filter(
                func => func.filterName !== name
            );
            this.customFilters.delete(name);
        }
    }

    /**
     * Reset all filters
     */
    resetAllFilters() {
        // Reset form controls
        $('#repeatTypeFilter').val('');
        $('#statusFilter').val('');
        $('#eligibilityFilter').val('');
        $('#repeatCountCheck').prop('checked', false);
        $('#repeatCountValue').val('1');
        $('#inFrameExonCheck').prop('checked', false);
        $('#exonSpanningCheck').prop('checked', false);
        $('#fullyCodingCheck').prop('checked', false);
        $('#singleRepeatCheck').prop('checked', false);
        $('#potentiallyRemovableCheck').prop('checked', false);
        
        // Clear all custom filters first, so the redraw below shows the unfiltered table
        this.customFilters.clear();
        $.fn.dataTable.ext.search = $.fn.dataTable.ext.search.filter(
            func => !func.filterName
        );

        // Clear DataTable search and redraw
        this.table.search('').columns().search('').draw();
    }

    /**
     * Populate filter dropdowns
     */
    populateFilterDropdowns(filterOptions) {
        this.populateRepeatTypeFilter(filterOptions.repeatTypes);
        this.populateEligibilityFilter(filterOptions.eligibilityValues);
    }

    /**
     * Populate repeat type filter dropdown
     */
    populateRepeatTypeFilter(repeatTypes) {
        const repeatTypeFilter = document.getElementById('repeatTypeFilter');
        repeatTypeFilter.innerHTML = '<option value="">All Types</option>';
        
        repeatTypes.forEach(type => {
            const option = document.createElement('option');
            option.value = type;
            option.textContent = type;
            repeatTypeFilter.appendChild(option);
        });
    }

    /**
     * Populate eligibility filter dropdown
     */
    populateEligibilityFilter(eligibilityValues) {
        const eligibilityFilter = document.getElementById('eligibilityFilter');
        eligibilityFilter.innerHTML = '<option value="">All</option>';
        
        eligibilityValues.forEach(value => {
            const option = document.createElement('option');
            option.value = value;
            option.textContent = value;
            eligibilityFilter.appendChild(option);
        });
    }
}
