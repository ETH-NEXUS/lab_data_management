import { computed, type ComputedRef } from 'vue'
import { useQuery } from '@tanstack/vue-query'
import { fetchInventoryStocks } from '~/composables/inventory/useInventoryStockQuery'
import { INVENTORY_STOCKS_ENDPOINT, INVENTORY_STOCKS_QUERY_KEY } from '~/types/inventory'

// The largest page the stock list allows, so one request is enough for almost every material.
const MATERIAL_STOCKS_PAGE_SIZE = 200

/**
 * Query key of the stock entries of one material.
 * It starts with the general stock key on purpose: every action that changes a stock entry
 * already invalidates that key, so this list is reloaded after it without extra code.
 *
 * Returned data example:
 * - `['inventory-stocks', 'by-material', 902]`
 */
export const getInventoryMaterialStocksQueryKey = (materialId: number) => [
  ...INVENTORY_STOCKS_QUERY_KEY,
  'by-material',
  materialId,
]

/**
 * Loads all stock entries of one material that are not archived, also the empty ones.
 *
 * Accepted data example:
 * - `computed(() => 902)`
 *
 * Returned query data example:
 * - `[{ id: 1299, quantity: '500.000000', ... }, { id: 1259, quantity: '400.000000', ... }, { id: 1052, quantity: '0.000000', ... }]`
 */
export const useInventoryMaterialStocksQuery = (materialIdRef: ComputedRef<number>) =>
  useQuery({
    queryKey: computed(() => getInventoryMaterialStocksQueryKey(materialIdRef.value)),
    enabled: computed(() => Number.isInteger(materialIdRef.value) && materialIdRef.value > 0),
    queryFn: () => {
      const startEndpoint = `${INVENTORY_STOCKS_ENDPOINT}?material=${materialIdRef.value}&page_size=${MATERIAL_STOCKS_PAGE_SIZE}`
      return fetchInventoryStocks(startEndpoint)
    },
  })
